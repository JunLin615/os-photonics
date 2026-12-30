"""Sharp quadratic interpolation error and true-coordinate slope crossover."""
from flint import arb_poly, ctx

from os_photonics.line_registration import standards

with ctx.workprec(150):
    x, z = arb_poly([0, 1]), arb_poly()
    case = dict(cosine=(x, z), sine=(z, z), remainder_N=0, transition=1, radius_rad=0,
                panels=16, anchors=[-1, 1], error=0, curvature=".5")
    r = standards(**case)
    # x_true=u±(1-u²)/4 attains the bound at the apparent origin.
    assert r["local_N"] == r["global_N"] == .25
    case.update(anchors=[-1, 0, 1])
    assert standards(**case)["local_N"] == .0625
    # A shift can transport an apparent point outside the ramp into it.
    case.update(cosine=(z, arb_poly([1])), transition=".0625", curvature=0, error=".125")
    assert standards(**case)["local_N"] == 2
    for bad in [dict(anchors=[]), dict(anchors=[-1, 1, 1]), dict(anchors=[0, 1]),
                dict(error=-1), dict(curvature=-1)]:
        try:
            standards(**dict(case, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
