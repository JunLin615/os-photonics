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

    # E[t]=0, E[t²]=1 fixes equal endpoint masses. A common bias
    # cancels in the average, but opposite biases at ±1 can reverse it.
    limits = dict(normalized_mean=[0, 0], second=[1, 1], third=[0, 0])
    model = dict(coefficients_N=[arb(".01"), arb(1)], remainder_N=arb(0))
    for bias, slope in (("-.05", ".475"), (".05", ".525")):
        grid = sample(model=model, mixing=".5", bias_range=[bias]*2, segments=32)
        bound = lower(grid=grid, limits=limits, direction=1, slopes_N=[slope, ".025", 0])
        assert arb(".009") < bound < arb(".011")
    variable = sample(model=model, mixing=".5", bias_range=["-.05", ".05"], segments=32)
    assert (variable["values_N"][32].lower()+variable["values_N"][-1].lower())/2 < 0

    from os_photonics.line_certificate import fixed_bias
    request = dict(model=model, limits=limits, mixing=".5", segments=32, direction=1,
                   proposals=[("-.05", [".475", ".025", 0]), (".05", [".525", ".025", 0])])
    assert fixed_bias(**request, floor_N=".009")["status"] == "excluded"
    assert fixed_bias(**request, floor_N=".011")["status"] == "unresolved"
