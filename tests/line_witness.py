"""Signed kernel mean, second moment, positive masses and uniform tails."""
from flint import arb, ctx
from os_photonics.line_witness import certify

with ctx.workprec(224):
    basis = [dict(coefficients_N=[arb(i)/2 for i in c], remainder_N=arb(".00001"))
             for c in ((0, 2), (1, 0, 1))]
    limits = dict(normalized_mean=[-.01, .01], second=[.24, .26], third=[-.01, .01])
    args = dict(basis=basis, positions=["-1/2", "1/2"], masses=[3, 3],
                mixing=".25", bias=".05", limits=limits)
    fit = certify(**args)
    assert fit["status"] == "inside"
    assert fit["force_N"][0].contains(0)
    second = arb(9)/64+arb(1)/48+arb(3)/16*arb(".05")
    assert fit["force_N"][1].contains(second)
    assert certify(**dict(args, masses=[3, 1]))["status"] == "outside"
    for case in (dict(masses=[3, -1]), dict(mixing="-1"), dict(bias=".34"),
                 dict(positions=["-1", "2"])):
        try:
            certify(**dict(args, **case))
        except ValueError:
            continue
        raise AssertionError(case)
