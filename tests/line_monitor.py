"""Complementary t and t² detectors with a shifted two-line mixture."""
from os_photonics.line_monitor import moments

base = dict(dark_counts=[20, 30], dark_duration_ratio=1, efficiency_error=0, red_gain=[1, 1],
            split_error=0, stationary=True, stable_dark=True, linear_poisson=True,
            unsaturated=True, power_response=True)
args = dict(source="synthetic", kind="synthetic", alpha=.005, same_spectrum=True,
            calibrated_support=True, linear=dict(base, counts=[60000020, 40000030]),
            quadratic=dict(base, counts=[25000020, 75000030]))
limits = moments(**args)
a, b = limits["normalized_mean"]
assert a < .2 < b and .5 < limits["rms_limit"] < .502
bad = dict(args, quadratic=dict(base, counts=[20, 100000030]))
assert moments(**bad)["status"] == "incompatible"
try:
    moments(**dict(args, same_spectrum=False))
except ValueError:
    pass
else:
    raise AssertionError("unmatched channels")

extra = moments(**args, cubic=dict(base, counts=[55000020, 45000030]))
assert extra["second"][0] < .25 < extra["second"][1]
assert extra["third"][0] < .1 < extra["third"][1]
