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

from cmath import exp
from os_photonics.probe_counts import common_phase

for half in (0., .01, 1., 3.14, 10.):
    a, e = common_phase(center=1+2j, radius=.05, half_rad=half)
    for t in (-half, .1*half, half):
        for u in (1, -1, 1j, -1j):
            assert abs((a+.05*u)*exp(1j*t)-a) <= e+1e-15
# Two contributions cancel for any common phase. Independent opposite
# phase drifts cannot be represented by a single post-projection rotation.
z, r = common_phase(center=.5-.5, radius=0, half_rad=.01)
assert z == 0 and r == 0
assert abs(.5*exp(.01j)-.5*exp(-.01j)) > .0099

from os_photonics.probe_counts import pilot


def balanced(z, photons):
    return [[round(photons*abs(z.conjugate()+v)**2/2)+10 for v in (1, -1, 1j, -1j)]]


n = 10**12
target = .3-.4j
for angle in (-3.14, -.001, 0., .2, 3.14):
    a = exp(1j*angle)
    args = dict(counts=balanced(a*target*exp(.001j), n), photons=n,
                pilot_counts=balanced(a, n), pilot_photons=n, alpha=.005, differential_rad=.001)
    fit = pilot(**args)
    assert abs(fit["centers"][0]-target) <= fit["errors"][0] < .00055
    wrong = pilot(**dict(args, differential_rad=0))
    assert abs(wrong["centers"][0]-target) > wrong["errors"][0]
assert pilot(**dict(args, pilot_counts=balanced(.5, n)))["status"] == "incompatible"
assert pilot(**dict(args, pilot_counts=[[0]*4], pilot_photons=1))["status"] == "unresolved"
