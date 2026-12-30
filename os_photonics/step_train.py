"""Project an equally spaced first-order response onto its per-step decay."""
from fractions import Fraction
from itertools import combinations
from .step_decay import _number, _seconds


def _constraints(low, high):
    # With A+B*r**i, each sample is a strip in the (A,B) plane.
    # Helly in two dimensions reduces feasibility to every triple.
    bounds = {}
    for i, j, k in combinations(range(len(low)), 3):
        left, right = bounds.get((j-i, k-i), (0, 1))
        # Middle value = w * first + (1-w) * last.
        for a, b in ((low[k]-high[j], low[i]-low[k]),
                     (low[j]-high[k], high[k]-high[i])):
            if b > 0:
                right = min(right, -a/b)
            elif b < 0:
                left = max(left, -a/b)
            elif a > 0:
                return None
        p, q = j-i, k-i
        if left > right or right <= 0 or left >= Fraction(q-p, q):
            return None
        bounds[p, q] = left, right
    return bounds


def _root(p, q, target, bits):
    """Bracket w=(r**p-r**q)/(1-r**q) = target by exact dyadics."""
    den = 1 << bits
    a, b = 0, den
    while b-a > 1:
        mid = (a+b)//2
        value = ((mid**p * den**(q-p)-mid**q)*target.denominator
                 - (den**q-mid**q)*target.numerator)
        if value == 0:
            return (Fraction(mid, den),)*2
        if value < 0:
            a = mid
        else:
            b = mid
    return Fraction(a, den), Fraction(b, den)


def solve(*, readings_K, errors_K, interval_s, clock_radius=None, bits=48):
    """Bound the common lifetime. Overlapping root brackets can leave status unresolved."""
    y, e = list(map(_number, readings_K)), list(map(_number, errors_K))
    step = _number(interval_s)
    clock = None if clock_radius is None else _number(clock_radius)
    if (len(y) < 3 or len(y) != len(e) or min(e) < 0 or step <= 0
            or (clock is not None and not 0 <= clock < 1)
            or type(bits) is not int or bits <= 0):
        raise ValueError("invalid sample train, spacing, clock radius or bisection depth")
    limits = _constraints([v-d for v, d in zip(y, e)], [v+d for v, d in zip(y, e)])
    if limits is None:
        return dict(status="incompatible")
    lo = inner_lo = Fraction(0)
    hi = inner_hi = Fraction(1)
    for (p, q), (left, right) in limits.items():
        if left > 0:
            a, b = _root(p, q, left, bits)
            lo, inner_lo = max(lo, a), max(inner_lo, b)
        if right < Fraction(q-p, q):
            a, b = _root(p, q, right, bits)
            inner_hi, hi = min(inner_hi, a), min(hi, b)
    if lo > hi:
        return dict(status="incompatible")
    status = "compatible" if inner_lo <= inner_hi and inner_hi > 0 and inner_lo < 1 else "unresolved"
    return dict(status=status, decay_outer=[str(lo), str(hi)],
                nominal_s=[_seconds(lo, step), _seconds(hi, step)],
                lifetime_s=None if clock is None else
                [_seconds(lo, step*(1-clock)), _seconds(hi, step*(1+clock))])


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
