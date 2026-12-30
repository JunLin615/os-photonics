"""Enumerate vertices including coincident starts and stops."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx
from os_photonics.line_timing import time_box

with ctx.workprec(224):
    for bounds in ([[-2, 1], [-2, 3], [-1, 1], [0, 4], [1, 4]],
                   [[0, 2]]*5, [[-1, 0], [0, 4], [1, 1], [0, 3], [0, 5]]):
        c = [3, -2, 4, -5]
        values = []
        knots = sorted(set(x for b in bounds for x in b))
        for t in product(knots, repeat=len(bounds)):
            if (t[0] < t[-1] and sorted(t) == list(t)
                    and all(a <= v <= b for v, (a, b) in zip(t, bounds))):
                values.append(F(sum(x*(b-a) for x, a, b in zip(c, t, t[1:])), t[-1]-t[0]))
        hull = time_box(list(map(arb, c)), bounds, variable_window=True)
        assert all(hull.contains(arb(str(v))) for v in values)
        assert abs(float(hull.lower())-float(min(values))) < 1e-7
        assert abs(float(hull.upper())-float(max(values))) < 1e-7
    try:
        time_box([arb(5)], [[1, 1], [1, 1]], variable_window=True)
    except ValueError:
        pass
    else:
        raise AssertionError("zero duration")
