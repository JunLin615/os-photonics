"""Signed kernel at both sides of the band with exact raw moments."""
from flint import arb, ctx
from os_photonics.line_monitor import blurred_moments, moments

with ctx.workprec(224):
    for t in (-.5, .5):
        sign = 1 if t > 0 else -1
        source = dict(normalized_mean=[t]*2, second=[t*t]*2, third=[t**3]*2,
                      sides=dict(sign=[sign]*2, absolute=[abs(t)]*2, signed_second=[t*abs(t)]*2))
        fit = blurred_moments(source, [".25"]*2, bias_range=[".05"]*2)
        for j, key in enumerate(("normalized_mean", "second", "third"), 1):
            total = arb(0)
            for k in range(3):
                u, weight = arb.legendre_p_root(3, k, weight=True)
                total += weight*(1+arb(".15")*sign*u)*((3*t+u)/4)**j/2
            assert fit[key][0] < total < fit[key][1]
    for bad in (["-.4", ".1"], [".2", ".1"], [0]):
        try:
            blurred_moments(source, [".25"]*2, bias_range=bad)
        except ValueError:
            continue
        raise AssertionError(bad)

channel = dict(counts=[50000000]*2, dark_counts=[0]*2, dark_duration_ratio=1,
               efficiency_error=0, red_gain=[1, 1], split_error=0, stationary=True,
               stable_dark=True, linear_poisson=True, unsaturated=True, power_response=True)
args = dict(source="synthetic", kind="synthetic", alpha=.005, same_spectrum=True,
            calibrated_support=True, linear=channel, quadratic=channel, cubic=channel)
plain = moments(**args)
false = moments(**args, sides=dict(sign=channel, absolute=channel, signed_second=channel))
assert false["status"] == "incompatible"
absolute = dict(channel, counts=[80000000, 20000000])
six = moments(**args, sides=dict(sign=channel, absolute=absolute, signed_second=channel))
assert 0 < plain["mean_limit"] < six["mean_limit"]
