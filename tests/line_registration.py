"""Sharp ramp and nonzero uniform tail without differentiating the tail."""
from flint import arb, arb_poly, ctx
from os_photonics.line_registration import slope

with ctx.workprec(150):
    z = arb_poly()
    args = dict(cosine=(z, arb_poly([1])), sine=(z, z), transition=".25",
                remainder_N=".125", radius_rad=0, panels=1)
    r = slope(**args)
    assert r["slope_N"] == 4 and r["residual_N"] == arb(".125")
    args.update(cosine=(arb_poly([1, -2]), z), sine=(arb_poly([0, 2]), z),
                radius_rad=".1", panels=17)
    r = slope(**args)
    ref = 2*(arb(".1").cos()+arb(".1").sin())
    assert 0 <= r["slope_N"]-ref < arb("1e-8")
    for bad in [dict(transition=0), dict(panels=0), dict(radius_rad=-1)]:
        try:
            slope(**dict(args, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
