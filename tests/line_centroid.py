"""Different positive gate shapes with independently known first moments."""
from math import exp
from os_photonics.standing_lines import timed_ratios

blank = [[0, 0]]
n = 10**11


def pair(t, p):
    gain = p*exp(.3*(t-.1)) + (1-p)*exp(.3*(t+.1))
    return [[n, round(gain*n)]]


def epoch(t, p):
    return dict(time_s=t, counts=[pair(t, p)], dark_counts=[blank])


args = dict(counts=pair(0, .9), dark_counts=blank, contrast=True, stable_dark=True,
            independent_poisson=True, equal_exposure=True, simultaneous=True,
            unsaturated=True, power_calibrated=True, alpha=".005", efficiency_error=".1")
fit = dict(before=epoch(-1, .25), after=epoch(1, .75), curvature_s2=0, balanced=True,
           proportional=True, support_s=[".1"]*3, centroid_offset_s=[".05", "-.08", "-.05"],
           centroid_error_s=[0]*3)
q, = timed_ratios(**args, calibration=fit)["ratios"]
assert q.contains(1) and .999 < q < 1.001
control = dict(fit, translated_half_s=".1", same_weights=True, support_s=[0]*3)
del control["centroid_offset_s"], control["centroid_error_s"]
wrong, = timed_ratios(**args, calibration=control)["ratios"]
assert wrong < .98
for bad in (dict(centroid_offset_s=[0, 0]), dict(centroid_error_s=[0, ".03", 0]),
            dict(centroid_error_s=[0, -1, 0]), dict(translated_half_s=".1", same_weights=True)):
    try:
        timed_ratios(**args, calibration=dict(fit, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
