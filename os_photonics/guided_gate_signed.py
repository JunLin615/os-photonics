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
