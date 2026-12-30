"""Signed pairs of disjoint uniform exposures with a common slew bound."""
from fractions import Fraction
from .guided_gate_floor import _distance


def signed_cost(positive, negative, interval, weight):
    """Worst signed mean minus point value, seconds per unit slew.

    positive and negative are (center_s, width_s). The coefficients
    are (1+weight, -weight). Jitter is not included here.
    """
    x, w = map(Fraction, positive)
    y, v = map(Fraction, negative)
    left, right = map(Fraction, interval)
    a = Fraction(weight)
    gap = abs(x-y)
    if min(w, v) <= 0 or 2*gap < w+v or a < 0 or left > right:
        raise ValueError("use disjoint gates, ordered interval and nonnegative weight")
    sign = 1 if y < x else -1
    cross = a/(1+a)

    def cost(t):
        # Reflect time so the negative gate is on the left. On the
        # positive gate its signed cumulative mass is (1+a)q-a.
        q = max(0, min(1, sign*(t-x)/w+Fraction(1, 2)))
        saving = q*q if q <= cross else cross-a*(1-q)**2
        return _distance(abs(t-x), w)+a*gap-w*saving

    return max(cost(left), cost(right))


def candidates(rows, gain_max, offset_max, slew):
    """Adjacent disjoint pairs whose floors might improve the single-gate bound."""
    ordered = sorted(rows)
    for left, right in zip(ordered, ordered[1:]):
        if 2*(right[0]-left[0]) < left[1]+right[1]:
            continue
        for positive, negative in ((left, right), (right, left)):
            x, w, j, y, e = positive
            b, v, k, z, f = negative
            for a in (Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
                # Maximum saving in time cost is w*a/(1+a).
                improvement = (y-e-z-f)/gain_max-slew*(abs(x-b)+j+k-w/(1+a))
                if improvement <= 0:
                    continue
                floor = ((1+a)*(y-e)-a*(z+f)-offset_max)/gain_max
                yield (x, w), (b, v), a, floor-slew*((1+a)*j+a*k)


def envelopes(rows, gain_max, offset_max, slew):
    """Parameters for nonnegative weight optimization on each adjacent pair."""
    if not slew:
        return
    ordered = sorted(rows)
    for left, right in zip(ordered, ordered[1:]):
        if 2*(right[0]-left[0]) < left[1]+right[1]:
            continue
        for positive, negative in ((left, right), (right, left)):
            x, w, j, y, e = positive
            b, _, k, z, f = negative
            penalty = (abs(x-b)+j+k-(y-e-z-f)/(gain_max*slew))/w
            if penalty < 1:
                yield x, w, 1 if x > b else -1, max(Fraction(0), penalty), (y-e-offset_max)/gain_max-slew*j


def optimal(t, x, w, direction, penalty, floor, slew):
    """Lower bound at t for the supremum over all nonnegative signed weights."""
    from math import isqrt
    q = max(0, min(1, direction*(t-x)/w+Fraction(1, 2)))
    square = (1-q)**2+penalty
    base = floor-slew*_distance(abs(t-x), w)
    if square >= 1:
        return base
    # Round the square root up to a multiple of 2^-64.
    scale = 1 << 64
    n, d = square.numerator*scale**2, square.denominator
    root = Fraction(1+isqrt((n-1)//d), scale) if n else 0
    return base+slew*w*(1-root)**2


def corners(positive, negative):
    """Worst negative shift and both positive shifts, with excess slew distances."""
    x, w, j = positive
    y, v, k = negative
    gap = abs(x-y)-(w+v)/2
    if gap < 0:
        raise ValueError("nominal overlap")
    first = min(gap, j)
    second = min(gap-first, k)
    away = y-second if x > y else y+second
    return ((x-first, w), (x+first, w)), (away, v), j-first, k-second


def robust_pairs(rows, gain_max, offset_max, slew):
    """Use exact cost on a rectangle of disjoint shifts and transport the excess."""
    ordered = sorted(rows)
    for left, right in zip(ordered, ordered[1:]):
        if 2*(right[0]-left[0]) < left[1]+right[1]:
            continue
        for positive, negative in ((left, right), (right, left)):
            x, w, j, y, e = positive
            b, _, k, z, f = negative
            ends, away, dp, dn = corners(positive[:3], negative[:3])
            for a in (Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(4)):
                # Even at nominal centers, the most a pair can save
                # over a single gate is w*a/(1+a) plus its jitter.
                if a*(y-e-z-f)/gain_max+slew*(j+w*a/(1+a)-a*abs(x-b)) <= 0:
                    continue
                floor = ((1+a)*(y-e)-a*(z+f)-offset_max)/gain_max
                yield ends, away, a, floor-slew*((1+a)*dp+a*dn)


def joint_pairs(rows, gain_max, offset_max, slew, *, ordered_only=False):
    """Continuous weights chosen separately for each possible disjoint shift."""
    if not slew:
        return
    ordered = sorted(rows)
    for left, right in zip(ordered, ordered[1:]):
        if 2*(right[0]-left[0]) < left[1]+right[1]:
            continue
        for positive, negative in ((left, right), (right, left)):
            x, w, _, y, e = positive
            b, _, _, z, f = negative
            if ordered_only:
                shifts = ordered_shifts(positive[:3], negative[:3])
                if shifts is None or abs(x-b) >= (w+negative[1])/2+positive[2]+negative[2]:
                    continue
                ends, away = shifts
                dp = dn = Fraction(0)
            else:
                ends, away, dp, dn = corners(positive[:3], negative[:3])
            direction = 1 if x > b else -1
            lo, hi = (end[0] for end in ends)
            # r = direction*(actual center - origin)/w.
            origin = away[0]+direction*((y-e-z-f)/(gain_max*slew)-dp-dn)
            if min(direction*(c-origin) for c in (lo, hi)) < w:
                yield lo, hi, w, direction, origin, (y-e-offset_max)/gain_max-slew*dp


def joint_floor(t, lo, hi, w, direction, origin, floor, slew):
    """Minimize the optimized floor over the remaining center interval."""
    # Breakpoints q=0,1, r=0 and possible exterior minimum r=1/4.
    points = [lo, hi, t-w/2, t+w/2, origin, origin+direction*w/4]
    return min(optimal(t, c, w, direction, max(Fraction(0), direction*(c-origin)/w), floor, slew)
               for c in points if lo <= c <= hi)


def ordered_shifts(positive, negative):
    """Full shifts if both edges remain ordered and the far gate is disjoint.

    Reflect the time axis if needed. With the negative gate on the
    left its most distant center must have a right edge no later than
    the earliest possible left edge of the positive gate.
    """
    x, w, j = map(Fraction, positive)
    y, v, k = map(Fraction, negative)
    if min(w, v) <= 0 or min(j, k) < 0:
        raise ValueError("positive widths and nonnegative shifts required")
    distance = abs(x-y)
    if distance-j-k < abs(w-v)/2 or distance-j+k < (w+v)/2:
        return None
    away = y-k if x > y else y+k
    return ((x-j, w), (x+j, w)), (away, v)
