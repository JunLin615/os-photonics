"""Exact polynomial means and a non-endpoint maximum."""
from fractions import Fraction as F
from flint import arb, arb_poly, ctx
from os_photonics.line_kernel_box import curves, envelope, controls

with ctx.workprec(224):
    t = F(1, 2)
    polynomials = curves(dict(coefficients_N=[arb(0), arb(1)]), [t], ["-.1", ".1"])
    for p, end in zip(polynomials[t], ("-.1", ".1")):
        assert p(arb(0)).contains(arb(".5"))
        assert p(arb(1)).overlaps(arb(end))
    value = envelope(polynomials, {t: 1}, [0, 1], arb(0))
    assert value.contains(arb(".5")) and value.contains(arb("-.1"))
    poly = arb_poly([0, 1, -1])
    assert controls(poly, arb(0), arb(1), 2)[1].contains(arb(".5"))
    assert envelope({t: [poly, poly]}, {t: -2}, [0, 1], arb(0)).contains(arb("-.5"))
