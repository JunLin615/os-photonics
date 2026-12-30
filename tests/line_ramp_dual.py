"""Exact dual span and independent point-mass checks with unmatched ramps."""
from fractions import Fraction as F

from flint import arb, arb_poly, ctx

from os_photonics.line_ramp_dual import certify

with ctx.workprec(150):
    x = arb_poly([0, 1])
    opts = dict(response=(x**3-2*x, arb_poly([2])), target=[1, 0, ".5", 0], transition=".3",
                ramp=".3", red=".5", coefficients=[-2, -2, 0, 1, 4], panels=7, remainder=0)
    exact = certify(**opts)
    assert exact.contains(0) and exact.rad() < arb("1e-30")
    for i in range(-10, 11):
        t = F(i, 10)
        red = (1+max(-1, min(1, 5*t)))/2
        z = t**3-2*t+2*max(-1, min(1, t/F(".3")))
        settings = dict(opts, target=[1, t, t*t, t**3], ramp=".2", red=red, remainder=F(1, 8))
        bound = certify(**settings)
        for sign in (-1, 1):
            assert bound.contains(arb(str(z+sign*F(1, 8))))
    for bad in [dict(transition=0), dict(ramp=-1), dict(panels=0), dict(red=2), dict(remainder=-1)]:
        try:
            certify(**dict(opts, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
