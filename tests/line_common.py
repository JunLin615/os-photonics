"""Averaged pilot magnitude, mismatched weights and vanishing visibility."""
from os_photonics.line_force import integrated_pilot

n = 10**10


def counts(z):
    return [[round(n*value) for value in (1+z.real, 1-z.real, 1-z.imag, 1+z.imag)]]


timing = dict(common_quadrature_weights=True, max_rate_rad_s=2., weight_distance_s=0.)
a = .4+.3j
args = dict(counts=counts(1j*a), photons=n, pilot_counts=counts(a), pilot_photons=n,
            differential_rad=0., alpha=.005, timing=timing)
fit = integrated_pilot(**args)
assert abs(fit["centers"][0]-1j) <= fit["errors"][0] < .001
weak = dict(args, pilot_counts=counts(0), counts=counts(0))
assert integrated_pilot(**weak)["status"] == "unresolved"
assert integrated_pilot(**dict(args, pilot_counts=counts(.9+.9j)))["status"] == "incompatible"
distorted = dict(args, counts=counts(1j*a+.01))
wrong = integrated_pilot(**distorted)
assert abs(wrong["centers"][0]-1j) > wrong["errors"][0]
safe = integrated_pilot(**dict(distorted, timing=dict(timing, weight_distance_s=.005)))
assert abs(safe["centers"][0]-1j) <= safe["errors"][0]
for bad in (dict(weight_distance_s=-.01), dict(common_quadrature_weights=False),
            dict(midpoint_lag_s=0.), dict(max_rate_rad_s=float("nan"))):
    try:
        integrated_pilot(**dict(args, timing=dict(timing, **bad)))
    except ValueError:
        continue
    raise AssertionError(bad)
