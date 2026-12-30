"""Rational bounds for paired affine windows sharing a moving split."""
from fractions import Fraction as F


def _extreme(f, low, high, sign):
    """Maximum of sign*f on an interval for quadratic f."""
    a, c = sign*f(low), sign*f(high)
    b = sign*f((low+high)/2)
    # In local coordinates t in [0,1], y = a + v*t + u*t².
    u = 2*(a+c-2*b)
    v = c-a-u
    if u < 0 and 0 < v < -2*u:
        return a-v*v/(4*u)
    return max(a, c)


def bound(*, density, knot, half_width, intervals, width=1, shared=True, split_range=None):
    """Bound a signed integral from normalized falling/rising means on each side.

    density supplies source density at 0, knot, 1. It is affine between
    these points. width is the physical span per unit local coordinate.
    Optional split_range restricts the actual split within the prior.
    Pass exact rationals. The unknown response must lie in [-1,1].
    """
    a, b, c = map(F, density)
    k, h, scale = map(F, (knot, half_width, width))
    pairs = [tuple(map(F, row)) for row in intervals]
    if (not 0 < k-h <= k+h < 1 or scale <= 0 or min(a, b, c) < 0
            or len(pairs) != 4 or any(not -1 <= l <= r <= 1 for l, r in pairs)):
        raise ValueError("expected interior split, positive width, density and four mean ranges")
    lo, hi = k-h, k+h
    if split_range is not None:
        lo, hi = map(F, split_range)
        if not k-h <= lo <= hi <= k+h:
            raise ValueError("split outside prior")
        h = max(abs(lo-k), abs(hi-k))
    left, right = (b-a)/k, (c-b)/(1-k)
    if min(b-abs(left)*h, b-abs(right)*h) < 0:
        raise ValueError("negative extrapolated source weight")

    def weights(s):
        return (a*s, (b+left*(s-k))*s, (b+right*(s-k))*(1-s), c*(1-s))

    pad = abs(left-right)*h*h
    result = []
    for index, sign in enumerate((-1, 1)):
        def maximum(f):
            return _extreme(f, lo, hi, sign)

        if shared:
            best = maximum(lambda s: sum(w*p[index] for w, p in zip(weights(s), pairs)))
        else:
            best = sum(maximum(lambda s: weights(s)[i]*p[index]) for i, p in enumerate(pairs))
        result.append(sign*scale*(best+pad)/2)
    return tuple(result)


def calibrate(*, gain, split, balanced=None, rising=None, mismatch=0):
    """Enclose T/C gain and split from independent net contrast standards.

    balanced has zero physical contrast. rising observes 2t-1 under the
    normalized rising ramp on [0,s], where s is within mismatch of the
    sample split. Both intervals refer to contrast before gain correction.
    """
    g, h = map(F, gain)
    lo, hi = map(F, split)
    d = F(mismatch)
    if not (0 < g <= h and 0 < lo <= hi < 1 and d >= 0):
        raise ValueError("invalid gain, split or mismatch")
    if balanced is not None:
        a, b = correct(interval=balanced, gain=(1, 1))
        if a == 1 or b == -1:
            return None
        g = max(g, (1+a)/(1-a))
        if b < 1:
            h = min(h, (1+b)/(1-b))
        if g > h:
            return None
    if rising is not None:
        a, b = correct(interval=rising, gain=(g, h))
        lo = max(lo, 3*(1+a)/4-d)
        hi = min(hi, 3*(1+b)/4+d)
        if lo > hi:
            return None
    return dict(gain=(g, h), split=(lo, hi))


def correct(*, interval, gain):
    """Invert contrast (T-C)/(T+C) for a relative T-port gain interval."""
    a, b = map(F, interval)
    g, h = map(F, gain)
    if not (-1 <= a <= b <= 1 and 0 < g <= h):
        raise ValueError("invalid contrast or gain")

    def invert(y, ratio):
        return (1+y-ratio*(1-y))/(1+y+ratio*(1-y))

    return invert(a, h), invert(b, g)
