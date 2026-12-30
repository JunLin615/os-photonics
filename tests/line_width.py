"""An interior knot attains an extremum beyond either endpoint."""
from fractions import Fraction as F
from flint import arb, ctx
from os_photonics.line_kernel_box import slope_table, width_envelope

with ctx.workprec(224):
    # At q=1 linear mean response reduces to b*clip(t/g).
    points = [F(1, 4), F(1, 2), F(1)]
    table = slope_table(dict(coefficients_N=[arb(0), arb(1)]), points, [1, 1])
    weights = dict(zip(points, [-2, 1, 0]))
    value = width_envelope(table, weights, arb(0), bias_range=[".1", ".1"], slope=0,
                           width_range=[0, 1])
    assert value.contains(arb("-.1")) and value.contains(arb(0))
    # Endpoints give 0 and .025, but g=.5 gives .05.
    weights = dict(zip(points, [-1, 1, 0]))
    value = width_envelope(table, weights, arb(0), bias_range=[".1", ".1"], slope=0,
                           width_range=[0, 1])
    assert value.contains(arb(".05")) and value.contains(arb(0)) and value < arb(".05001")
