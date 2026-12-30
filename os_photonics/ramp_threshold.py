"""Continuous split tolerance for a negative change under exact ramp observations."""
from fractions import Fraction as F
from .ramp_shape import _compose, _hull, ramps


def threshold(*, polynomial, density, knot, width, change, direction, maximum, tolerance):
    """Bracket where the upper shift reaches zero for a fixed generating polynomial.

    change is its signed integral relative to a specified baseline. The
    competing responses need only be measurable and bounded by one.
    """
    p = tuple(map(F, polynomial))
    a, b, c = map(F, density)
    k, scale, delta, end, tol = map(F, (knot, width, change, maximum, tolerance))
    if (not p or direction not in (-1, 1) or not 0 < k < 1 or not 0 < k+direction*end < 1
            or min(a, b, c) < 0 or scale <= 0 or delta >= 0 or not 0 < tol <= end):
        raise ValueError("expected negative change, interior split range and positive tolerance")
    jump = (c-b)/(1-k)-(b-a)/k
    low, high = _hull(p, F(0), F(1))
    if low <= -1 or high >= 1:
        return dict(status="unresolved", reason="response hull")
    if not jump:
        return dict(status="negative", upper=delta)
    # The block where y is opposite the desired endpoint sign must
    # clear the split by at least the width of the mismatch triangle.
    sign = 1 if jump > 0 else -1
    edges = sorted((k, k+direction*end))
    means = ramps(p, edges)
    # Measure u away from the split. With a later split, the left
    # interval is reversed, so the rising mean is the original falling one.
    pairs = means[:2][::-1] if direction > 0 else means[2:]
    mass = (2+sum(max(-sign*x for x in pair) for pair in pairs))/4
    first = (1+min(-sign*x for x in pairs[1]))/4
    length = k if direction > 0 else 1-k
    clearance = first/mass-mass/2
    if clearance < end/(length+end):
        return dict(status="unresolved", reason="endpoint clearance", clearance=clearance)

    coeff = _compose(p, k, F(direction))

    def upper(d):
        triangle = sum(v*d**(j+2)/(j+2) for j, v in enumerate(coeff))
        return delta+scale*(abs(jump)*d*d/2-jump*triangle)

    if upper(end) < 0:
        return dict(status="negative", upper=upper(end), clearance=clearance)
    lo, hi = F(0), end
    while hi-lo > tol:
        mid = (lo+hi)/2
        if upper(mid) < 0:
            lo = mid
        else:
            hi = mid
    return dict(status="bracketed", distance=(lo, hi), upper=(upper(lo), upper(hi)),
                clearance=clearance)
