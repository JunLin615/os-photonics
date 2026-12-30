"""Necessary duration limits for arbitrary drives with a sustained floor."""
from .guided_depth_trap import _source, _profile
from .guided_green_bound import _validate
from .guided_recovery import _memory
from .film_loads import _finite


def _mode(thermal, rate):
    """Normalized homogeneous solution. Return its support entrance if positive."""
    from math import pi, cos, sin, sqrt
    cap = thermal["cap"]
    bf = sqrt(rate*cap["capacity_J_m3K"]/cap["conductivity_W_mK"])
    bs = sqrt(rate*thermal["capacity_J_m3K"]/thermal["conductivity_W_mK"])
    u, v = bf*cap["thickness_m"], bs*thermal["height_m"]
    if not (0 < u < pi/2 and 0 < v < pi/2):
        return None
    flux = cap["conductivity_W_mK"]*bf*sin(u)
    top = cos(u)-cap["contact_m2K_W"]*flux
    rear = top*cos(v)-flux*sin(v)/(bs*thermal["conductivity_W_mK"])
    return top if top > 0 and rear > 0 else None


def _increment(thermal, q, rates, elapsed, modes=()):
    """Film lower profile of a nonnegative step held for at least elapsed."""
    import numpy as np
    dc, _, _, _ = _profile(thermal, q, 0.)
    # DC is concave within each cell. The shifted profile is also
    # nonnegative and concave and its maximum is at the front.
    peaks = np.array([_profile(thermal, q, 0., decay=r)[1][0].real for r in rates])
    if not np.isfinite(peaks).all() or not np.all(peaks >= dc[0]):
        raise ArithmeticError("invalid shifted response")
    tail = (peaks[:, None]*np.exp(-np.outer(rates, elapsed))).min(axis=0)
    for rate, top in modes:
        tail = np.minimum(tail, (dc[0]/top)*np.exp(-rate*elapsed))
    return np.maximum(0., np.minimum(dc[1:], dc[:-1])-tail[:, None])


def plateau(*, pump, thermal, bath_K, floor_W, segments, rounds, guard_K, step_s,
            rates_per_s, mode_rates_per_s=()):
    """Check a lower power floor, valid from a full-domain start at or above bath."""
    import numpy as np
    _validate(pump, thermal, [bath_K, bath_K], segments)
    memory = _memory(thermal)
    if (not all(_finite(x) and x > 0 for x in (guard_K, step_s, memory))
            or type(rounds) is not int or rounds < 1 or not _finite(step_s*rounds)
            or not isinstance(rates_per_s, (list, tuple)) or not rates_per_s
            or not all(_finite(r) and r > 0 and r*memory < 1 for r in rates_per_s)):
        raise ValueError("check positive rounds, power, time, guard and subcritical rates")
    floors = [floor_W]*rounds if _finite(floor_W) else floor_W
    if (not isinstance(floors, (tuple, list)) or len(floors) != rounds
            or not all(_finite(p) and p > 0 for p in floors)
            or any(a > b for a, b in zip(floors, floors[1:]))):
        raise ValueError("use a positive constant or nondecreasing list of floors")
    if (not isinstance(mode_rates_per_s, (tuple, list))
            or not all(_finite(r) and r > 0 for r in mode_rates_per_s)):
        raise ValueError("expected positive candidate mode rates")
    modes = [(r, _mode(thermal, r)) for r in mode_rates_per_s]
    modes = [(r, t) for r, t in modes if t is not None]
    upper = np.full(segments, pump["valid_K"][1], float)
    previous = np.zeros(segments)
    lower = np.full(segments, bath_K, float)
    history = []
    response = np.zeros((rounds, segments))
    out = dict(status="unresolved", limit_s=None, history=history)
    if mode_rates_per_s:
        out["accepted_mode_rates_per_s"] = [r for r, t in modes]
    for j in range(rounds):
        source = _source(pump, lower, upper)
        if source is None:
            return dict(out, status="unresolved_inverse")
        current = np.maximum(previous, floors[j]*source[0])
        if not np.isfinite(current).all():
            return dict(out, status="unresolved_numerical")
        if np.any(current > previous):
            times = step_s*np.arange(1, rounds-j+1)
            response[j:] += _increment(thermal, current-previous, rates_per_s, times, modes)
        previous = current
        # Intersect with every earlier valid lower estimate.
        lower = np.maximum(lower, bath_K+response[j])
        gap = float(max(lower-upper))
        history.append(dict(elapsed_s=(j+1)*step_s, lower_power_W=float(sum(current)), gap_K=gap))
        if gap > 0:
            if gap > guard_K:
                out.update(status="exit", limit_s=(j+1)*step_s)
            break
    return out
