"""Necessary conditions for an in-range periodic collocation solution."""
from .film_loads import _finite
from .guided_depth_cycle import _grid, _thermal
from .guided_depth_floquet import _loss
from .guided_contraction import _variation
from .guided_feedback import pump_jacobian


def orbit_box(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
              degree, phases, order, rounds, guard_K):
    """Enclose all discrete sampled fixed points, excluding roundoff."""
    return _intersect(pump=pump, thermal=thermal, incident_W=incident_W, peak_W=peak_W, bath_K=bath_K,
                      frequency_Hz=frequency_Hz, degree=degree, phases=phases, order=order,
                      rounds=rounds, guard_K=guard_K, verify=None)


def _intersect(*, pump, thermal, incident_W, peak_W, bath_K, frequency_Hz,
               degree, phases, order, rounds, guard_K, verify):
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

    def image(low, high):
        mid = .5*(low+high)
        width = .5*(high-low)
        nominal, jac = _loss(pump, mid, d, light)
        delta = _variation(pump, d, mid, width, light, np.zeros_like(light))
        if delta is None:
            return None
        # Keep cancellation within the linearized source at each phase.
        center = bath_K+(op @ nominal[..., None])[..., 0].sum(axis=1)
        bound = abs(op @ jac)+abs(op) @ delta
        radius = (bound @ width[..., None])[..., 0].sum(axis=1)
        return center, radius, bound

    boxes = []
    for step in range(rounds):
        response = image(low, high)
        if response is None:
            return dict(status="unresolved_inverse", boxes=boxes)
        center, radius, _ = response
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
    if verify is not None:
        return verify(low, high, image)
    return dict(status="unresolved_overlap", boxes=boxes)


def fixed_point(*, expansion_K, inclusion_K, max_ratio, segments, range_guard_K, **settings):
    """Test self-mapping and contraction after necessary intersections.

    Returns exact-arithmetic criteria evaluated in floating point. This
    concerns the discrete fixed point, not stability of a free perturbation.
    """
    import numpy as np
    from .guided_temperature_range import extrema
    if (not all(_finite(v) and v > 0 for v in (expansion_K, inclusion_K, max_ratio, range_guard_K))
            or max_ratio >= 1 or type(segments) is not int or segments < 1):
        raise ValueError("check box expansion, inclusion margin, ratio and range grid")
    lo, hi = settings["pump"]["valid_K"]
    bath = settings["bath_K"]

    def verify(low, high, image):
        left, right = low-expansion_K, high+expansion_K
        if left.min() < lo or right.max() > hi:
            return dict(status="unresolved_expansion")
        response = image(left, right)
        if response is None:
            return dict(status="unresolved_inverse")
        center, radius, bound = response
        ratio = float(bound.sum(axis=(1, 3)).max())
        margin = float(min((center-radius-left).min(), (right-center-radius).min()))
        info = dict(ratio=ratio, inclusion_K=margin)
        if not (ratio < max_ratio and margin > inclusion_K):
            return dict(info, status="unresolved_inclusion")
        # Use the mapped center (which already belongs to the retained
        # frequency subspace) and the sample radii for every coefficient.
        rise = np.fft.rfft(center-bath, axis=0, norm="forward")[:settings["order"]+1]
        row = extrema(rise_fourier_K=rise, bath_K=bath, segments=segments)
        transform = _grid(settings["degree"])[1]
        penalty = float((2*settings["order"]+1)*(abs(transform) @ radius.mean(axis=0)).sum())
        interval = (row["minimum_K"][0]-penalty, row["maximum_K"][1]+penalty)
        return dict(info, status="unique_discrete", center_K=center, radius_K=radius,
                    polynomial_error_K=penalty, temperature_interval_K=interval,
                    in_range=interval[0] > lo+range_guard_K and interval[1] < hi-range_guard_K)

    row = _intersect(**settings, verify=verify)
    row.pop("boxes", None)
    return row
