"""Deterministic mean-count control for a changing optical phase and reference."""
from cmath import exp
from os_photonics.line_force import integrated_pilot

n = 10**10


def counts(angles):
    return [[round(n*sum(abs(exp(-1j*x)+ref)**2 for x in angles)/4)
             for ref in (1, -1, 1j, -1j)]]


timing = dict(common_quadrature_weights=True, max_rate_rad_s=2., weight_distance_s=0.)
args = dict(counts=counts([-.4, .4]), photons=n, pilot_counts=counts([-.2, .2]),
            pilot_photons=n, differential_rad=0., alpha=.005, timing=timing)
motion = dict(signal_width_s=.2, optical_span_rad=.4, matched_force_weights=True,
              constant_power_ratio=True)
truth = exp(.2j).real
fit = integrated_pilot(**args, motion=motion)
wrong = integrated_pilot(**args)
assert fit["minimum_modulus"] <= truth < 1
assert abs(fit["centers"][0]-truth) <= fit["errors"][0]
assert abs(wrong["centers"][0]-truth) > wrong["errors"][0]
for bad in (dict(matched_force_weights=False), dict(constant_power_ratio=False),
            dict(optical_span_rad=-.1), dict(signal_width_s=float("nan"))):
    try:
        integrated_pilot(**args, motion=dict(motion, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
