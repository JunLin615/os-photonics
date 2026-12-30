"""Necessary conditions for an in-range periodic collocation solution."""
from .film_loads import _finite
from .guided_depth_cycle import _grid, _thermal
from .guided_depth_floquet import _loss
from .guided_contraction import _variation
from .guided_feedback import pump_jacobian


def orbit_box(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
              degree, phases, order, rounds, guard_K):
    """Enclose all discrete sampled fixed points, excluding roundoff."""
    import numpy as np
    film = thermal["cap"]
    if (not all(type(v) is int and v > 0 for v in (degree, phases, order, rounds))
            or degree < 2 or phases <= 2*order
            or not all(_finite(v) and v > 0 for v in (incident_W, peak_W, bath_K, frequency_Hz,
                       guard_K, thermal["area_m2"], thermal["height_m"], film["thickness_m"]))
            or peak_W > incident_W
            or not all(_finite(v[k]) and v[k] > 0 for v in (thermal, film)
                       for k in ("conductivity_W_mK", "capacity_J_m3K"))
            or not _finite(film["contact_m2K_W"]) or film["contact_m2K_W"] < 0
            or not np.isclose(film["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check grid, light, heat parameters and common film depth")
    pump_jacobian(**pump, temperature_K=[bath_K])
    n = degree+1
    d = _grid(degree)[0]
    omega = 2*np.pi*frequency_Hz*np.arange(order+1)
    heat = _thermal(thermal, omega, d)[:, :n]
    kernel = np.fft.irfft(heat, n=phases, axis=0)
    idx = np.arange(phases)
    op = kernel[idx[:, None]-idx]
    light = incident_W+peak_W*np.cos(2*np.pi*idx/phases)
    low, high = (np.full((phases, n), t, dtype=float) for t in pump["valid_K"])
    boxes = []
    for step in range(rounds):
        mid = .5*(low+high)
        width = .5*(high-low)
        nominal, jac = _loss(pump, mid, d, light)
        delta = _variation(pump, d, mid, width, light, np.zeros_like(light))
        if delta is None:
            return dict(status="unresolved_inverse", boxes=boxes)
        # Keep cancellation within the linearized source at each phase.
        center = bath_K+(op @ nominal[..., None])[..., 0].sum(axis=1)
        bound = abs(op @ jac)+abs(op) @ delta
        radius = (bound @ width[..., None])[..., 0].sum(axis=1)
        if not np.isfinite(center).all() or not np.isfinite(radius).all():
            return dict(status="unresolved_numerical", boxes=boxes)
        new_low = np.maximum(low, center-radius)
        new_high = np.minimum(high, center+radius)
        gap = new_low-new_high
        if gap.max() > 0:
            i, j = np.unravel_index(gap.argmax(), gap.shape)
            return dict(status="excluded" if gap.max() > guard_K else "unresolved_gap", boxes=boxes,
                        iteration=step+1, phase_index=int(i), depth_index=int(j), gap_K=float(gap.max()),
                        current_K=[low[i, j], high[i, j]], mapped_K=[center[i, j]-radius[i, j],
                                                                     center[i, j]+radius[i, j]])
        boxes.append((new_low, new_high))
        if np.array_equal(low, new_low) and np.array_equal(high, new_high):
            break
        low, high = new_low, new_high
    return dict(status="unresolved_overlap", boxes=boxes)
