"""Rational positive measures matching moments through order three."""
from fractions import Fraction
from itertools import combinations
from math import prod


def spectrum(positions, masses):
    """Coalesce and normalize a finite power spectrum on [-1,1]."""
    if not positions or len(positions) != len(masses):
        raise ValueError("aligned nonempty positions and masses required")
    out = {}
    for t, p in zip(map(Fraction, positions), map(Fraction, masses)):
        if abs(t) > 1 or p <= 0:
            raise ValueError("require positive mass and normalized positions")
        out[t] = out.get(t, 0)+p
    total = sum(out.values())
    return {t: p/total for t, p in out.items()}


def mix(a, b, weight):
    """Mix normalized spectra, giving weight to the second one."""
    w = Fraction(weight)
    if not 0 <= w <= 1:
        raise ValueError("require weight in [0,1]")
    points = sorted(a.keys() | b.keys())
    result = {t: (1-w)*a.get(t, 0)+w*b.get(t, 0) for t in points}
    return {t: p for t, p in result.items() if p}


def moments(measure):
    return tuple(sum(p*t**j for t, p in measure.items()) for j in range(4))


def alternatives(measure, extra=()):
    """Yield the input, then feasible endpoints along five-node null directions."""
    original = spectrum(list(measure), list(measure.values()))
    target = moments(original)
    points = sorted(set(original).union(map(Fraction, extra)))
    if max(map(abs, points)) > 1:
        raise ValueError("support outside [-1,1]")
    yield original
    for subset in combinations(points, 5):
        direction = {t: 1/prod(t-u for u in subset if u != t) for t in subset}
        for sign in (-1, 1):
            step = min(original.get(t, 0)/abs(v) for t, v in direction.items() if sign*v < 0)
            if not step:
                continue
            candidate = {t: original.get(t, 0)+sign*step*direction.get(t, 0) for t in points}
            if min(candidate.values()) < 0 or moments(candidate) != target:
                raise ArithmeticError("moment or positivity check failed")
            yield {t: p for t, p in candidate.items() if p}
