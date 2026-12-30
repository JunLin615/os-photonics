"""Interior stationary point, exactly cancelling pair and quadrature drive."""
from flint import arb, ctx
from os_photonics.line_extrema import extrema

with ctx.workprec(224):
    a, b = arb(".2").cos(), arb(".2").sin()
    one = extrema(lines_N=[(a, b)], error_rad=".3")["common_N"]
    assert one.contains(1) and one.contains(arb(".5").cos()) and one > arb(".87")
    pair = extrema(lines_N=[(a, b), (-a, -b)], error_rad=".3")
    assert abs(pair["common_N"]) < arb("1e-40")
    assert pair["independent_N"].contains(1-arb(".5").cos())
    quad = extrema(lines_N=[(arb(0), arb(1))], error_rad=".3")["independent_N"]
    assert quad.contains(arb(".3").sin()) and abs(quad) < arb(".3")
    fixed = extrema(lines_N=[(arb(1), arb(0))], error_rad=0)
    assert fixed["common_N"] == 1 and fixed["independent_N"] == 1
