"""Continuous cosine moments of equivalent triangular surface distributions."""

from .film_loads import _vector
from .guided_patch import _transfer


def trace_modes(*, size_m, xy_m, triangles, nodal, orders, lumped=False):
    """Project nodal actions [node, column] on a conforming planar P1 mesh.

    Return raw cosine integrals without zero/nonzero mode multipliers,
    signed densities, and residual nodal actions under consistent testing.
    The domain is contained in [0,Lx] x [0,Ly]. No overlapping faces.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    xy, faces, loads = map(np.asarray, (xy_m, triangles, nodal))
    if (not _vector(size_m, 2) or min(size_m) <= 0 or not _vector(orders, 2)
            or any(type(i) is not int or i < 0 for i in orders) or type(lumped) is not bool
            or xy.ndim != 2 or xy.shape[1] != 2 or xy.dtype.kind not in "fiu"
            or not np.isfinite(xy).all() or np.any(xy < 0) or np.any(xy > size_m)
            or faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
            or not faces.size or faces.min() < 0 or faces.max() >= len(xy)
            or len(np.unique(faces)) != len(xy)
            or loads.ndim != 2 or len(loads) != len(xy) or not loads.size
            or loads.dtype.kind not in "fiu" or not np.isfinite(loads).all()):
        raise ValueError("need valid 2D triangles, active nodes, finite real columns and orders")
    xy, loads = xy.astype(float), loads.astype(float)
    vertices = xy[faces]
    jac = vertices[:, 1:]-vertices[:, :1]
    det = np.linalg.det(jac)
    if np.any(det == 0):
        raise ValueError("degenerate triangle")
    block = abs(det)[:, None, None]*(np.eye(3)+1)/24
    i, j = np.broadcast_arrays(faces[:, :, None], faces[:, None, :])
    mass = coo_matrix((block.ravel(), (i.ravel(), j.ravel())), shape=(len(xy),)*2).tocsc()
    density = loads/np.asarray(mass.sum(axis=1)) if lumped else splu(mass).solve(loads)
    f = density[faces]
    gradient = np.linalg.solve(jac, f[:, 1:]-f[:, :1])

    # Integrate f exp(i q.r) by parts on every face twice. The first
    # boundary term uses the linear trace, the second the constant gradient.
    # Evaluate q=(kx,±ky) together and take the real part of their mean.
    kx = np.arange(orders[0]+1)[:, None]*np.pi/size_m[0]
    ky = np.arange(-orders[1], orders[1]+1)[None]*np.pi/size_m[1]
    q2 = kx*kx+ky*ky
    q2[0, orders[1]] = 1.
    integral = np.zeros((*q2.shape, loads.shape[1]))
    # Combine equal edges before evaluating the frequency grid.
    edges = {}
    for t, face in enumerate(faces):
        for u, v in zip(face, np.roll(face, -1)):
            key = min(u, v), max(u, v)
            sign = np.sign(det[t])*(1 if u < v else -1)
            if key not in edges:
                edges[key] = [0., np.zeros_like(gradient[t])]
            edges[key][0] += sign
            edges[key][1] += sign*gradient[t]

    from scipy.special import spherical_jn

    for (u, v), (count, jump) in edges.items():
        dx, dy = xy[v]-xy[u]
        mx, my = (xy[v]+xy[u])/2
        normal = (kx*dy-ky*dx)/q2
        phase = kx*mx+ky*my
        s = (kx*dx+ky*dy)/2
        avg = np.sinc(s/np.pi)
        real = normal*np.cos(phase)
        base = real*avg/q2
        integral += (base*kx)[..., None]*jump[0]+(base*ky)[..., None]*jump[1]
        if count:
            slope = spherical_jn(1, abs(s))*np.sign(s)
            integral += (count*normal*np.sin(phase)*avg/2)[..., None]*(density[u]+density[v])
            integral += (count*real*slope/2)[..., None]*(density[v]-density[u])
    n = orders[1]
    result = (integral[:, n:]+integral[:, n::-1])/2
    tested = mass @ density
    result[0, 0] = tested.sum(axis=0)
    if not np.isfinite(result).all():
        raise ValueError("nonfinite surface projection")
    return dict(moments=result, density=density, residual=tested-loads)


def trace_budget(*, size_m, pump_m, positive_m, negative_m, moments, frequency_Hz,
                 conductivity_W_mK, capacity_J_m3K, E_Pa, nu, alpha_per_K,
                 density_kg_m3, mass_per_s, heat_W, force_N, discrete_m):
    """Split a differential path into pump, probe, mixed, and remaining terms.

    Input moments are for actual power, axial force and a signed probe.
    discrete_m contains the two discrete responses from these same loads.
    """
    import numpy as np
    from .guided_patch import guided_patch

    m = np.asarray(moments)
    measured = np.asarray(discrete_m)
    if (m.ndim != 3 or m.shape[2] != 3 or not m.size or m.dtype.kind not in "fiu"
            or not np.isfinite(m).all() or measured.shape != (2,) or measured.dtype.kind not in "fiuc"
            or not np.isfinite(measured).all()):
        raise ValueError("need power, force and probe moments, and heat and force paths")
    nx, ny, _ = m.shape
    args = dict(size_m=size_m, pump_m=pump_m, frequency_Hz=frequency_Hz,
                conductivity_W_mK=conductivity_W_mK, capacity_J_m3K=capacity_J_m3K,
                E_Pa=E_Pa, nu=nu, alpha_per_K=alpha_per_K, density_kg_m3=density_kg_m3,
                mass_per_s=mass_per_s, heat_W=heat_W, force_N=force_N, orders=[nx-1, ny-1])
    pos, neg = [guided_patch(**args, probe_m=p) for p in (positive_m, negative_m)]
    reference = np.array([pos[k]-neg[k] for k in ("heat", "force")])
    x, y, h = size_m
    kx = np.arange(nx)[:, None]*np.pi/x
    ky = np.arange(ny)[None]*np.pi/y

    def rect(bounds):
        return np.prod(np.broadcast_arrays(*[np.cos(k*((a+b)/2))*np.sinc(k*(b-a)/(2*np.pi))
                                             for k, (a, b) in zip((kx, ky), bounds)]), axis=0)

    k2 = kx*kx+ky*ky
    omega = 2*np.pi*frequency_Hz
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    a = h*np.sqrt(k2+1j*omega*capacity_J_m3K/conductivity_W_mK)
    b = h*np.sqrt((mu*k2+density_kg_m3*(-omega**2+1j*omega*mass_per_s))/axial)
    heat, force = _transfer(a, b)
    scale = 2*h/(x*y)*(1.+(kx != 0))*(1.+(ky != 0))
    kernels = np.stack([-scale*heat*alpha_per_K*(1+nu)/(1-nu)*h/conductivity_W_mK,
                        scale*force/axial], axis=-1)
    load = rect(pump_m)[..., None]*[heat_W, force_N]
    probe = rect(positive_m)-rect(negative_m)
    dp = m[:, :, :2]-load
    dr = m[:, :, 2]-probe

    def path(p, r):
        return (kernels*p*r[..., None]).sum(axis=(0, 1))

    pump, readout, mixed = path(dp, probe), path(load, dr), path(dp, dr)
    total = measured-reference
    residual = total-pump-readout-mixed
    parts = dict(reference=reference, total=total, pump=pump, readout=readout, mixed=mixed,
                 residual=residual)
    return {key: np.append(v, v.sum()) for key, v in parts.items()}
