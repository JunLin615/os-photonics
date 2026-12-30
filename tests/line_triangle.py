"""Analytic moments and ramp crossing at the peak."""
from fractions import Fraction as F
from flint import arb, arb_poly, ctx
from os_photonics.line_free import broaden
from os_photonics.line_triangle import average, vertices

with ctx.workprec(224):
    x = arb_poly([0, 1])
    for h in (F("0.0001"), F("0.5"), F(1)):
        for t in (-1, F(1, 3), 0, 1):
            for k, expected in enumerate(broaden({t: 1}, h, "triangle")):
                value = average((x**k, arb_poly()), t, h, F(1, 5))
                assert (value*expected.denominator).contains(expected.numerator) and value.rad() < arb("1e-50")
        for g, expected in ((0, h/3), (h, h/6), (2*h, h/12)):
            value = average((arb_poly(), x), 0, h, g)
            assert (value*expected.denominator).contains(expected.numerator)
points = [-1, 0, F(1, 3), 1]
target = broaden({0: 1}, ".1", "triangle")
assert vertices(points, target, ".1") == [{0: 1}]
assert vertices(points, target, ".2") == []
