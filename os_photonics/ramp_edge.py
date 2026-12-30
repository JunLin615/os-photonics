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


def bound(*, density, knot, half_width, intervals, width=1, shared=True):
    """Bound a signed integral from normalized falling/rising means on each side.

    density supplies source density at 0, knot, 1. It is affine between
    these points. width is the physical span per unit local coordinate.
    Pass exact rationals. The unknown response must lie in [-1,1].
    """
    a, b, c = map(F, density)
    k, h, scale = map(F, (knot, half_width, width))
    pairs = [tuple(map(F, row)) for row in intervals]
    if (not 0 < k-h <= k+h < 1 or scale <= 0 or min(a, b, c) < 0
            or len(pairs) != 4 or any(not -1 <= l <= r <= 1 for l, r in pairs)):
        raise ValueError("expected interior split, positive width, density and four mean ranges")
    left, right = (b-a)/k, (c-b)/(1-k)
    if min(b-abs(left)*h, b-abs(right)*h) < 0:
        raise ValueError("negative extrapolated source weight")

    def weights(s):
        return (a*s, (b+left*(s-k))*s, (b+right*(s-k))*(1-s), c*(1-s))

    pad = abs(left-right)*h*h
    result = []
    for index, sign in enumerate((-1, 1)):
        def maximum(f):
            return _extreme(f, k-h, k+h, sign)

        if shared:
            best = maximum(lambda s: sum(w*p[index] for w, p in zip(weights(s), pairs)))
        else:
            best = sum(maximum(lambda s: weights(s)[i]*p[index]) for i, p in enumerate(pairs))
        result.append(sign*scale*(best+pad)/2)
    return tuple(result)
