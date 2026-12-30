"""Full-spectrum guided paths from nodal powers and a peak density prior."""
from .film_loads import _finite
from .guided_patch import _transfer, guided_patch
from .guided_trace import trace_modes


def density_range(*, xy_m, triangles, power_W, peak_W_m2, force_N_W, size_m, positive_m, negative_m,
                  frequency_Hz, conductivity_W_mK, capacity_J_m3K, E_Pa, nu, alpha_per_K,
                  density_kg_m3, mass_per_s, orders):
    """Bound differential heat/force/joint reflected paths on an uncoated support.

    The conforming receiver must tile the whole front. Assume nonnegative
    absorbed flux bounded by peak_W_m2 and pressure proportional to flux.
    Bounds are conditional on existence of such a field.
    """
    import numpy as np

    xy, faces, loads = map(np.asarray, (xy_m, triangles, power_W))
    if (not _finite(peak_W_m2) or peak_W_m2 <= 0 or not _finite(force_N_W)
            or loads.ndim != 1 or not loads.size or loads.dtype.kind not in "fiu"
            or not np.isfinite(loads).all() or min(loads) < 0 or max(loads) == 0):
        raise ValueError("require nonnegative nodal powers, positive peak and known pressure ratio")
    power = float(loads.astype(float).sum())
    # Reuse the forward validation including the pole check.
    for probe in (positive_m, negative_m):
        guided_patch(size_m=size_m, pump_m=positive_m, probe_m=probe, heat_W=power,
                     force_N=force_N_W*power, frequency_Hz=frequency_Hz, orders=orders,
                     conductivity_W_mK=conductivity_W_mK, capacity_J_m3K=capacity_J_m3K,
                     E_Pa=E_Pa, nu=nu, alpha_per_K=alpha_per_K,
                     density_kg_m3=density_kg_m3, mass_per_s=mass_per_s)
    x, y, h = size_m
    area = x*y
    kx, ky = [np.arange(n+1)*np.pi/d for n, d in zip(orders, size_m)]
    k2 = kx[:, None]**2+ky**2
    mult = (1.+(kx[:, None] != 0))*(1.+(ky != 0))
    omega = 2*np.pi*frequency_Hz
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    a = h*np.sqrt(k2+1j*omega*capacity_J_m3K/conductivity_W_mK)
    b = h*np.sqrt((mu*k2+density_kg_m3*(-omega**2+1j*omega*mass_per_s))/axial)
    heat, force = _transfer(a, b)
    hscale = -2*h**2*alpha_per_K*(1+nu)/((1-nu)*area*conductivity_W_mK)
    fscale = 2*h*force_N_W/(area*axial)

    def rect(bounds):
        return np.outer(*[np.cos(k*((a+b)/2))*np.sinc(k*(b-a)/(2*np.pi))
                          for k, (a, b) in zip((kx, ky), bounds)])

    probe = rect(positive_m)-rect(negative_m)
    coeff = (mult*probe)[..., None]*np.stack((hscale*heat, fscale*force), axis=-1)
    coeff = np.dstack((coeff, coeff.sum(axis=2)))
    # Form a continuous P1 interpolant of each truncated readout kernel.
    # Subtracting any such function from the kernel preserves its work
    # against the unknown density perpendicular to the P1 space.
    geometry = dict(size_m=size_m[:2], xy_m=xy_m, triangles=triangles, orders=orders)
    row = trace_modes(**geometry, nodal=loads[:, None])
    density = row["density"][:, 0]
    vertices = xy.astype(float)[faces]
    areas = abs(np.linalg.det(vertices[:, 1:]-vertices[:, :1]))/2
    if not np.isclose(areas.sum(), area, rtol=1e-10, atol=0):
        raise ValueError("need a receiver tiling the whole front")
    basis_x, basis_y = np.cos(np.outer(xy[:, 0], kx)), np.cos(np.outer(xy[:, 1], ky))
    nodal = np.column_stack([((basis_x @ v)*basis_y).sum(axis=1) for v in coeff.transpose(2, 0, 1)])
    local = nodal[faces]
    integrated = (areas[:, None, None]/12)*(local+local.sum(axis=1, keepdims=True))
    tested = np.zeros_like(nodal)
    np.add.at(tested, faces.ravel(), integrated.reshape(-1, 3))
    interpolated = trace_modes(**geometry, nodal=np.column_stack((tested.real, tested.imag)))["moments"]
    center = (row["moments"]*coeff).sum(axis=(0, 1))
    field_norm = area*(abs(coeff)**2/mult[..., None]).sum(axis=(0, 1))
    inner = (coeff.conj()*(interpolated[..., :3]+1j*interpolated[..., 3:])).sum(axis=(0, 1))
    interp_norm = (nodal.conj()*tested).sum(axis=0).real
    residual = field_norm+interp_norm-2*inner.real
    energy = power*peak_W_m2
    available = energy-loads @ density
    if available < -1e-10*energy or np.any(residual < -1e-10*(field_norm+interp_norm)):
        raise ValueError("incompatible density cap or unresolved field energy")
    low = np.sqrt(max(0., available)*np.maximum(0., residual))

    # Bound the omitted probe spectrum by Parseval, then take the
    # supremum of the damped guided kernel over the omitted indices.
    cutoff = min((n+1)*np.pi*h/d for n, d in zip(orders, size_m))
    margin = mu-density_kg_m3*(omega*h/cutoff)**2
    if margin <= 0:
        return dict(status="unresolved", reason="omitted propagating orders")
    beta = np.sqrt(margin/axial)
    decay = np.expm1(-2*cutoff)*np.expm1(-2*beta*cutoff)
    ht = 4*abs(hscale)/((1+beta)*cutoff**2*decay)
    ft = abs(fscale)/(beta*cutoff*np.tanh(beta*cutoff))
    pa, pb = [np.prod([v-u for u, v in r]) for r in (positive_m, negative_m)]
    overlap = np.prod([max(0., min(v, t)-max(u, s))
                       for (u, v), (s, t) in zip(positive_m, negative_m)])
    full = area*(1/pa+1/pb-2*overlap/(pa*pb))
    omitted = max(0., full-(mult*probe**2).sum())
    tail = np.array([ht, ft, ht+ft])*np.sqrt(max(0., area*energy-power**2)*omitted)
    if not np.isfinite([center, low, tail]).all():
        raise ValueError("nonfinite path bound")
    return dict(status="bounded", center_m=center, mapping_m=low, tail_m=tail, radius_m=low+tail)
