"""Interior-field diagnostics for homogeneous guided supports."""
from .film_loads import _finite, _vector


def interior_fields(*, size_m, nodes_m, moments, frequency_Hz, conductivity_W_mK,
                    capacity_J_m3K, E_Pa, nu, density_kg_m3, mass_per_s):
    """Return continuous temperature K and reflected path adjoint m/N at nodes.

    Supply [kx index, ky index, power/probe] raw cosine integrals. Rear
    is clamped and at zero rise, sides insulated and shear free.
    """
    import numpy as np

    p, m = np.asarray(nodes_m), np.asarray(moments)
    if (not _vector(size_m, 3) or min(size_m) <= 0 or p.ndim != 2 or p.shape[1] != 3
            or not p.size or p.dtype.kind not in "fiu" or not np.isfinite(p).all()
            or np.any(p < 0) or np.any(p > size_m) or m.ndim != 3 or m.shape[2] != 2
            or not m.size or m.dtype.kind not in "fiu" or not np.isfinite(m).all()
            or not all(_finite(v) and v > 0 for v in (conductivity_W_mK, capacity_J_m3K, E_Pa, density_kg_m3))
            or not _finite(nu) or not -1 < nu < .5 or not _finite(frequency_Hz) or frequency_Hz < 0
            or not _finite(mass_per_s) or mass_per_s < 0):
        raise ValueError("need interior coordinates, power and probe moments, and physical constants")
    x, y, h = size_m
    omega = 2*np.pi*frequency_Hz
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    kx = np.arange(m.shape[0])*np.pi/x
    ky = np.arange(m.shape[1])*np.pi/y
    k2 = kx[:, None]**2+ky**2
    weight = (1.+(kx[:, None] != 0))*(1.+(ky != 0))*h/(x*y)
    a = h*np.sqrt(k2+1j*omega*capacity_J_m3K/conductivity_W_mK)
    b = h*np.sqrt((mu*k2+density_kg_m3*(-omega**2+1j*omega*mass_per_s))/axial)

    def field(z, index, factor):
        denominator = 1+np.exp(-2*z)
        if np.any(abs(denominator) < 1e-12):
            raise ValueError("unresolved pole")
        prefactor = factor*weight*m[:, :, index]/denominator
        output = np.empty(len(p), complex)
        for depth in np.unique(p[:, 2]):
            ids = np.flatnonzero(p[:, 2] == depth)
            t = depth/h
            ratio = np.divide(-np.expm1(-2*z*(1-t)), z,
                              out=np.full_like(z, 2*(1-t)), where=z != 0)
            kernel = prefactor*ratio*np.exp(-z*t)
            xp, ix = np.unique(p[ids, 0], return_inverse=True)
            yp, iy = np.unique(p[ids, 1], return_inverse=True)
            bx = np.cos(np.outer(xp, kx))
            by = np.cos(np.outer(yp, ky))
            output[ids] = ((bx @ kernel)[ix]*by[iy]).sum(axis=1)
        if not np.isfinite(output).all():
            raise ValueError("nonfinite interior field")
        return output

    return field(a, 0, 1/conductivity_W_mK), field(b, 1, 2/axial)


def interior_budget(*, nodes_m, tetrahedra, force_z_N, E_Pa, nu, alpha_per_K,
                    temperature_K, adjoint_m_N, fields, reference_m, mapped_m):
    """Split discrete minus reference OPD using nodal interpolants as an intermediate."""
    import numpy as np

    xyz, cells = np.asarray(nodes_m), np.asarray(tetrahedra)
    n = len(xyz)
    def values(a, shape):
        a = np.asarray(a)
        if a.shape != shape or a.dtype.kind not in "fiuc" or not np.isfinite(a).all():
            raise ValueError("need finite and conforming arrays")
        return a

    if (xyz.dtype.kind not in "fiu" or cells.ndim != 2 or not cells.size or cells.shape[1] != 4
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= n
            or not _finite(E_Pa) or E_Pa <= 0 or not _finite(nu) or not -1 < nu < .5
            or not _finite(alpha_per_K)):
        raise ValueError("require linear tetrahedra and isotropic constants")
    ref = values(reference_m, (2,))
    mapped = values(mapped_m, (2,))
    force = values(force_z_N, (n,))
    temp = values(temperature_K, (n,))
    probe = values(adjoint_m_N, (n,))
    def phasor(key):
        pair = values(fields[key], (2, n))
        return pair[0]+1j*pair[1]

    dt = phasor("temperature_K")-temp
    dv = phasor("axial_adjoint_m_N")-probe
    vertices = values(xyz, (n, 3)).astype(float)[cells]
    edges = vertices[:, 1:]-vertices[:, :1]
    volume = abs(np.linalg.det(edges))/6
    gradient = np.linalg.inv(edges)[:, 2, :]
    factor = E_Pa*alpha_per_K/(1-2*nu)

    def coupling(t, v):
        u = v[cells]
        strain = (gradient*(u[:, 1:]-u[:, :1])).sum(axis=1)
        return factor*((volume*strain) @ t[cells].mean(axis=1))

    def path(t, v):
        return np.array([coupling(t, v), force @ v])

    parts = dict(total=path(temp+dt, probe+dv)-ref, mapping=mapped-ref,
                 interpolation=path(temp, probe)-mapped,
                 temperature=np.array([coupling(dt, probe), 0.]),
                 adjoint=path(temp, dv), mixed=np.array([coupling(dt, dv), 0.]))
    if not np.isfinite(list(parts.values())).all():
        raise ValueError("nonfinite path contribution")
    return {k: np.append(v, v.sum()) for k, v in parts.items()}
