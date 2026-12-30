"""Balanced phase convention, confidence widths and count-domain controls."""
from os_photonics.probe_counts import infer

# z = .3 + .4i gives normalized powers 0.925, .325, 1.025, .225.
def exposures(n):
    return [[n*i//1000+17 for i in (925, 325, 1025, 225)]]


for n in (10**10, 10**12, 10**14):
    args = dict(counts=exposures(n), photons=n, alpha=.005)
    plain = infer(**args)
    z, r = plain["centers"][0], plain["errors"][0]
    assert abs(z-(.3-.4j)) <= r < 10/n**.5
    for count, (a, b) in zip(args["counts"][0], plain["intervals"][0]):
        assert a < count < b
    drift = infer(**args, phase_error_rad=.001)
    assert drift["errors"][0] > r+.0007
    paired = infer(**dict(args, counts=args["counts"]*2))
    assert paired["errors"][0] > r
assert infer(counts=[[0]*4], photons=1, alpha=.01)["centers"] == [0j]
for bad in ([], [[1, 1]], [[1, 0, -1, 0]], [[1, 2, 3, 4.]]):
    try:
        infer(counts=bad, photons=2, alpha=.01)
    except ValueError:
        continue
    raise AssertionError("invalid counts accepted")
