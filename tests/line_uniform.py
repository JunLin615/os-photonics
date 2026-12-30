"""Direct linear and quadratic moment checks for continuous incident mixtures."""
from fractions import Fraction as F
from flint import arb, ctx
from os_photonics.line_uniform import average, response, transferred

with ctx.workprec(224):
    assert transferred([1, 1, 1, 1], 1) == (1, 0, F(1, 3), 0)
    assert transferred([1, 1, 1, 1], ".5") == (1, F(1, 2), F(1, 3), F(1, 4))
    # At q=1, first moment equals b*rho. The interval [0,1] has
    # mean clipped ramp .75 at transition .5.
    linear = response([arb(0), arb(1)], 1, ".1")
    assert average(linear, 1, ".5", ".5").overlaps(arb(".075"))
    assert average(linear, 0, 0, 0).contains(0)
    assert average(linear, -1, ".5", 0).overlaps(arb("-.1"))
    quadratic = response([arb(".5"), arb(0), arb(".5")], 0, 0)
    assert average(quadratic, 1, ".5", 0).overlaps(arb(1)/3)
