"""Exact bounds from paired normalized ramp means for a one-knot source."""
from fractions import Fraction as F


def _block(mass, first):
    """An interval of unit density with the requested first two moments."""
    if not 0 <= mass <= 1 or not mass*mass <= 2*first <= mass*(2-mass):
        raise ValueError("no bounded response with these moments")
    center = first/mass if mass else F(0)
    return center-mass/2, center+mass/2


def extrema(*, means, split, density, knot, width=1):
    """Return sharp signed integral limits and piecewise ±1 responses.

    Supply exact falling/rising means left then right. The integrand
    is any measurable response in [-1,1] times a source affine between
    its values at 0, knot, 1. No continuity or shape prior on response.
    """
    s, k, scale = map(F, (split, knot, width))
    a, b, c = map(F, density)
    values = list(map(F, means))
    if (not 0 < s < 1 or not 0 < k < 1 or scale <= 0 or min(a, b, c) < 0
            or len(values) != 4 or any(abs(y) > 1 for y in values)):
        raise ValueError("invalid split, knot, width, source or means")
    slope = (b-a)/k
    jump = (c-b)/(1-k)-slope

    def primitive(t):
        return a*t+(slope*t*t+jump*max(t-k, 0)**2)/2

    result = []
    for sign in (1, -1):
        total = F(0)
        segments = []
        for i, (lo, hi) in enumerate(((F(0), s), (s, F(1)))):
            fall, rise = values[2*i:2*i+2]
            mass = (2+sign*(fall+rise))/4
            first = (1+sign*rise)/4
            x, y = _block(mass, first)
            left, right = lo+x*(hi-lo), lo+y*(hi-lo)
            total += sign*(2*(primitive(right)-primitive(left))-primitive(hi)+primitive(lo))
            segments.extend((u, v, level) for u, v, level in
                            ((lo, left, -sign), (left, right, sign), (right, hi, -sign)) if u < v)
        result.append(dict(value=total*scale, segments=segments))
    if jump < 0:
        result.reverse()
    return dict(lower=result[0], upper=result[1])
