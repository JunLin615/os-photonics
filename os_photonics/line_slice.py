"""Opposite signs at one exact linear monitor reading on a convex family."""
from fractions import Fraction as F


def _projection(readings, margins):
    # Endpoints of the closed projection occur at retained vertices
    # or where an edge meets zero margin. Only edges from a strictly
    # positive vertex are needed. Return None for no strict interior.
    good = [i for i, m in enumerate(margins) if m > 0]
    if not good:
        return None
    lo, hi = min(readings[i] for i in good), max(readings[i] for i in good)
    for i in good:
        for j, m in enumerate(margins):
            if m <= 0 and not lo <= readings[j] <= hi:
                x = readings[i]+(readings[j]-readings[i])*margins[i]/(margins[i]-m)
                lo, hi = min(lo, x), max(hi, x)
    return lo, hi


def _weights(readings, margins, target):
    # At a fixed reading an extremal mixture uses at most two vertices.
    best = F(0)
    result = None
    for i, x in enumerate(readings):
        if x == target and margins[i] > best:
            best, result = margins[i], {i: F(1)}
        if x < target:
            for j, y in enumerate(readings):
                if y > target:
                    p = (target-x)/(y-x)
                    value = (1-p)*margins[i]+p*margins[j]
                    if value > best:
                        best, result = value, {i: 1-p, j: p}
    return result


def opposite(*, readings, bounds, floor):
    """Find two convex mixtures with equal reading and strict opposite signs.

    Supply one scalar reading and one (lower, upper) response enclosure per
    vertex, and a nonnegative near-zero floor in response units. Both
    observables must mix linearly. None means the supplied enclosures
    cannot certify a pair by convex averaging. Returns index-weight maps.
    """
    x = list(map(F, readings))
    pairs = [(F(a), F(b)) for a, b in bounds]
    limit = F(floor)
    if not x or len(x) != len(pairs) or limit < 0 or any(a > b for a, b in pairs):
        raise ValueError("expected paired readings, ordered bounds and nonnegative floor")
    margins = ([a-limit for a, b in pairs], [-b-limit for a, b in pairs])
    projections = [_projection(x, side) for side in margins]
    if None in projections:
        return None
    lo, hi = max(a for a, b in projections), min(b for a, b in projections)
    if lo > hi:
        return None
    target = (lo+hi)/2
    positive, negative = (_weights(x, side, target) for side in margins)
    if positive and negative:
        return dict(reading=target, positive=positive, negative=negative)
    return None
