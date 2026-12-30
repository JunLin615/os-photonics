"""Independent arm errors include opposite endpoints, and zero signal is allowed."""
from flint import arb, ctx
from os_photonics.standing_lines import dark_ratios

args = dict(counts=[[100100000, 200300000]], dark_counts=[[100000, 300000]],
            alpha=".005", efficiency_error=".01", stable_dark=True, equal_exposure=True,
            independent_poisson=True, simultaneous=True, unsaturated=True, power_calibrated=True)
with ctx.workprec(224):
    p, = dark_ratios(**args)["ratios"]
    assert p.contains(arb(202)/99) and p.contains(arb(198)/101)
    assert 1.95 < p < 2.05
    zero, = dark_ratios(**dict(args, counts=[[100100000, 300000]]))["ratios"]
    assert zero.contains(0) and zero < .001
    assert dark_ratios(**dict(args, counts=args["dark_counts"]))["status"] == "unresolved"
    for bad in (dict(stable_dark=False), dict(efficiency_error=1), dict(dark_counts=[])):
        try:
            dark_ratios(**dict(args, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)

with ctx.workprec(224):
    q, = dark_ratios(**args, contrast=True)["ratios"]
    assert q.contains(arb(202)/99) and q.contains(arb(198)/101)
    assert q.rad() < p.rad()
    empty = dict(args, contrast=True, counts=args["dark_counts"])
    assert dark_ratios(**empty)["status"] == "unresolved"
    reverse_zero = dict(args, contrast=True, dark_counts=[[0, 0]], counts=[[10**6, 0]])
    z, = dark_ratios(**reverse_zero)["ratios"]
    assert z.contains(0) and z < .001
