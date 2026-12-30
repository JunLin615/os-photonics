"""Sharp secant curvature, ramp kinks, constant response and serialized lookup."""
from fractions import Fraction as F
import json

from flint import arb, arb_poly, ctx
from os_photonics.line_split_table import design, half_gap_N, red

with ctx.workprec(150):
    x = arb_poly([0, 1])
    z = arb_poly()
    opts = dict(transition=1, panels=2, bits=8, remainder_N=0)
    t = design(response=(x*x, z), **opts)
    assert red(t, ".5") == F(1, 2)
    assert F(t["error_N"]) == F(1, 4)
    constant = design(response=(arb_poly([2]), z), **opts)
    assert F(constant["span_N"]) == 0 and red(constant, 1) == 0
    ramp = design(response=(z, arb_poly([1])), **dict(opts, transition=".25", panels=1))
    r = json.loads(json.dumps(ramp))
    assert [red(r, j) for j in (-1, "-.25", 0, ".25", 1)] == [0, 0, F(1, 2), 1, 1]
    assert F(r["slope"]) == 2
    assert F(r["error_N"]) == 0
    b = half_gap_N(cosine=r, sine=constant, radius_rad=0, half_error=0, shift=".125")
    assert b == arb(".5")
