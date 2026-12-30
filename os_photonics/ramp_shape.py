"""Conditional response amplitudes from two ramps with uncertain shared split."""
from fractions import Fraction as F
from math import comb


def _compose(poly, a, b):
    """Power coefficients of p(a+b*x)."""
    return [b**k*sum(c*comb(j, k)*a**(j-k) for j, c in enumerate(poly) if j >= k)
            for k in range(len(poly))]


def _hull(poly, low, high):
    c = _compose(poly, low, high-low)
    n = len(c)-1
    hull = [sum(c[j]*F(comb(i, j), comb(n, j)) for j in range(i+1)) for i in range(n+1)]
    return min(hull), max(hull)


def ramps(poly, split):
    """Range of each normalized mean, left falling/rising then right falling/rising."""
    p = tuple(map(F, poly))
    low, high = map(F, split)
    if not p or not 0 < low <= high < 1:
        raise ValueError("expected power coefficients and interior split interval")
    out = []
    for reverse in (False, True):
        q = _compose(p, F(1), F(-1)) if reverse else p
        a, b = (1-high, 1-low) if reverse else (low, high)
        for rising in (reverse, not reverse):
            # On the right use t = 1-(1-s)u, exchanging ramp directions.
            moments = [2*c/(j+2)/(1 if rising else j+1) for j, c in enumerate(q)]
            out.append(_hull(moments, a, b))
    return out


def infer(*, base, change, left, amplitude, residual):
    """Use only the first two means to constrain a scalar shape amplitude.

    base and change are four interval pairs returned by ramps. Relax
    correlations across split and mean coefficients. None means empty.
    """
    p, q, data = [[tuple(map(F, row)) for row in table] for table in (base, change, left)]
    a, b = map(F, amplitude)
    e = F(residual)
    if (len(p) != 4 or len(q) != 4 or len(data) != 2 or e < 0 or a > b
            or any(lo > hi for lo, hi in p+q+data)):
        raise ValueError("invalid interval or table dimensions")
    feasible = []
    for sign, lo, hi in ((1, max(a, 0), b), (-1, max(-b, 0), -a)):
        for (l, h), (u, v), (x, y) in zip(p, q, data):
            if sign < 0:
                u, v = -v, -u
            # u*m <= y-l+e and v*m >= x-h-e for magnitude m.
            for slope, rhs in ((u, y-l+e), (-v, h+e-x)):
                if slope > 0:
                    hi = min(hi, rhs/slope)
                elif slope < 0:
                    lo = max(lo, rhs/slope)
                elif rhs < 0:
                    hi = F(-1)
        if lo <= hi:
            feasible.extend((sign*lo, sign*hi))
    if not feasible:
        return None
    ends = min(feasible), max(feasible)
    right = []
    for (l, h), pair in zip(p[2:], q[2:]):
        values = [s*t for s in ends for t in pair]
        right.append((l+min(values)-e, h+max(values)+e))
    return dict(amplitude=ends, right=right)
