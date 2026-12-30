"""Analytic zero-count limit, gain scaling and conserved total counter power."""
from flint import arb, ctx
from os_photonics.standing_lines import power_ratios, force

args = dict(counts=[[1000, 0]], relative_gain=[".9", ".9"], alpha=".01", zero_dark=True,
            independent_poisson=True, simultaneous=True, unsaturated=True, power_calibrated=True)
with ctx.workprec(224):
    q, = power_ratios(**args)["ratios"]
    # Reverse channel is empty. Its binomial upper probability solves
    # (1-p)^1000 = .005, so the upper power ratio is (200^.001-1)/.9.
    exact = ((arb(200).log()/1000).exp()-1)/arb(".9")
    assert q.contains(0) and q.contains(exact) and q.upper()-exact < arb("1e-10")
    assert power_ratios(**dict(args, counts=[[0, 1000]]))["status"] == "unresolved"
    assert power_ratios(**dict(args, counts=[[0, 0]]))["status"] == "unresolved"
    x, = power_ratios(**dict(args, counts=[[1000000, 900000]]))["ratios"]
    assert x.contains(1)
    basis = [(arb(1), arb(0)), (arb(2), arb(0))]
    for sign in (-1, 1):
        value = force(basis=basis, ratios=[arb(1)+sign/2, arb(1)-sign/2])
        assert value.contains(sign/2)
    for bad in (dict(zero_dark=False), dict(relative_gain=[2, 1]), dict(counts=[[1, -1]])):
        try:
            power_ratios(**dict(args, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
