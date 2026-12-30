"""Analytic T2 broadening, exact center jump and between-node minimum."""
from flint import arb, ctx
from os_photonics.line_certificate import sample, lower

with ctx.workprec(224):
    model = dict(coefficients_N=[arb(0), arb(0), arb(1)], remainder_N=arb(0))
    grid = sample(model=model, mixing=".25", bias_range=["-.05", ".05"], segments=16)
    for x, y in zip(grid["points"], grid["values_N"]):
        center = 2*((3*x/4)**2+arb(1)/48)-1
        shift = 3*abs(x)*arb(".05")/4
        assert y.overlaps(center+shift) and y.overlaps(center-shift)
    model = dict(coefficients_N=[arb(0), arb(1)], remainder_N=arb(0))
    grid = sample(model=model, mixing=".5", bias_range=[".1", ".1"], segments=16)
    assert grid["values_N"][0] < 0 and grid["values_N"][17] > 0
    assert (grid["values_N"][0]+grid["values_N"][17]).contains(0)
    # (t-.25)^2 has a zero halfway between sampled nodes.
    model = dict(coefficients_N=list(map(arb, (.5625, -.5, .5))), remainder_N=arb(0))
    grid = sample(model=model, mixing=0, bias_range=[0, 0], segments=2)
    assert min(grid["values_N"]) > 0
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    bound = lower(grid=grid, limits=limits, direction=1, slopes_N=[0, 0, 0])
    assert bound <= 0
    for bad in (dict(mixing=2), dict(bias_range=[0, 1]), dict(segments=-1),
                dict(model=dict(model, remainder_N=arb(-1)))):
        try:
            sample(**dict(dict(model=model, mixing=0, bias_range=[0, 0], segments=2), **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
