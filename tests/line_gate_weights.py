"""Enumerate every vertex with all but one coordinate on a box face."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx
from os_photonics.line_segments import weight_box

with ctx.workprec(224):
    limits = [["1/10", "2/5"], [0, "3/10"], ["1/5", "1/2"], [0, "2/5"]]
    c = [-4, 1, -1, 3]
    values = []
    for free in range(len(c)):
        for p in product(*limits):
            w = list(map(F, p))
            w[free] += 1-sum(w)
            lo, hi = map(F, limits[free])
            if lo <= w[free] <= hi:
                values.append(sum(x*y for x, y in zip(w, c)))
    bound = weight_box(list(map(arb, c)), limits)
    assert all(bound.contains(arb(str(v))) for v in values)
    assert float(bound.upper())-float(max(values)) < 1e-7
    assert float(min(values))-float(bound.lower()) < 1e-7
    for invalid in ([[1, 1]]*4, [[0, "1/8"]]*4, limits[:2], [[1, 0]]*4):
        try:
            weight_box(list(map(arb, c)), invalid)
        except ValueError:
            continue
        raise AssertionError(invalid)
