"""Independent steady-rise and first-order decay calibration constraints."""
from math import isfinite, log


def _positive(interval):
    a, b = map(float, interval)
    if not 0 < a <= b < float("inf"):
        raise ValueError("expected finite positive interval")
    return a, b


def scale(*, nominal_K, observed_K):
    """Common multiplier from positive steady temperature-rise intervals."""
    a, b = _positive(nominal_K)
    x, y = _positive(observed_K)
    if x/b <= 0 or not isfinite(y/a):
        raise ArithmeticError("unresolved power scale")
    return x/b, y/a


def clock(*, early_K, late_K, separation_s, lifetime_s):
    """Fractional clock offset bracket for one unforced exponential decay.

    Both instantaneous rises have the same unknown positive initial
    amplitude. Return None for no possible positive elapsed time.
    """
    a, b = _positive(early_K)
    x, y = _positive(late_K)
    t, u = _positive(lifetime_s)
    if not 0 < separation_s < float("inf"):
        raise ValueError("expected positive nominal separation")
    if b <= x:
        return None
    lo = max(0., log(a)-log(y))*t/separation_s
    hi = (log(b)-log(x))*u/separation_s
    if not 0 < hi < float("inf") or hi-1 <= -1 or lo > hi:
        raise ArithmeticError("unresolved fractional clock interval")
    return lo-1, hi-1


def intersect(*, boxes, offset=None, multiplier=None):
    """Clip existing outer boxes. None means no constraint on that coordinate."""
    result = []
    a, b = offset if offset is not None else (-1., float("inf"))
    c, d = multiplier if multiplier is not None else (0., float("inf"))
    if not -1 <= a <= b or not 0 <= c <= d:
        raise ValueError("invalid calibration limits")
    for lo, hi, x, y in boxes:
        if not (-1 < lo <= hi < float("inf") and 0 <= x <= y < float("inf")):
            raise ValueError("invalid clock-power box")
        left, right, low, high = max(lo, a), min(hi, b), max(x, c), min(y, d)
        if left <= right and low <= high:
            result.append((left, right, low, high))
    return result
