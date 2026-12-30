"""Necessary duration limits for arbitrary drives with a sustained floor."""
from .guided_depth_trap import _source, _profile
from .guided_green_bound import _validate
from .guided_recovery import _memory
from .film_loads import _finite


def _increment(thermal, q, rates, elapsed):
    """Film lower profile of a nonnegative step held for at least elapsed."""
    import numpy as np
    dc, _, _, _ = _profile(thermal, q, 0.)
    # DC is concave within each cell. The shifted profile is also
    # nonnegative and concave and its maximum is at the front.
    peaks = np.array([_profile(thermal, q, 0., decay=r)[1][0].real for r in rates])
    if not np.isfinite(peaks).all() or not np.all(peaks >= dc[0]):
        raise ArithmeticError("invalid shifted response")
    tail = (peaks[:, None]*np.exp(-np.outer(rates, elapsed))).min(axis=0)
    return np.maximum(0., np.minimum(dc[1:], dc[:-1])-tail[:, None])


def plateau(*, pump, thermal, bath_K, floor_W, segments, rounds, guard_K, step_s, rates_per_s):
    """Check a lower power floor, valid from a full-domain start at or above bath."""
    import numpy as np
    _validate(pump, thermal, [bath_K, bath_K], segments)
    memory = _memory(thermal)
    if (not all(_finite(x) and x > 0 for x in (floor_W, guard_K, step_s, memory))
            or type(rounds) is not int or rounds < 1 or not _finite(step_s*rounds)
            or not isinstance(rates_per_s, (list, tuple)) or not rates_per_s
            or not all(_finite(r) and r > 0 and r*memory < 1 for r in rates_per_s)):
        raise ValueError("check positive rounds, power, time, guard and subcritical rates")
    upper = np.full(segments, pump["valid_K"][1], float)
    previous = np.zeros(segments)
    lower = np.full(segments, bath_K, float)
    history = []
    response = np.zeros((rounds, segments))
    out = dict(status="unresolved", limit_s=None, history=history)
    for j in range(rounds):
        source = _source(pump, lower, upper)
        if source is None:
            return dict(out, status="unresolved_inverse")
        current = np.maximum(previous, floor_W*source[0])
        if not np.isfinite(current).all():
            return dict(out, status="unresolved_numerical")
        if np.any(current > previous):
            times = step_s*np.arange(1, rounds-j+1)
            response[j:] += _increment(thermal, current-previous, rates_per_s, times)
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
