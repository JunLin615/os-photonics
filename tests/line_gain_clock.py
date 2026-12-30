"""Unequal time spacing and exact geometric reference gain."""
from os_photonics.standing_lines import timed_ratios

blank = [[0, 0]]
light = [[100000000000, 100000000000]]
args = dict(counts=light, dark_counts=blank, contrast=True, stable_dark=True,
            independent_poisson=True, equal_exposure=True, simultaneous=True,
            unsaturated=True, power_calibrated=True, alpha=".005", efficiency_error=".001")


def epoch(t, gain):
    return dict(time_s=t, counts=[[[10**11, int(10**11*gain)]]], dark_counts=[blank])


before, after = epoch(-2, .25), epoch(1, 2)
fit = dict(before=before, after=after, curvature_s2=0, balanced=True, fixed_per_epoch=True)
q, = timed_ratios(**args, calibration=fit)["ratios"]
assert q.contains(1) and .9999 < q < 1.0001
for bad in (dict(before=after), dict(curvature_s2=-1), dict(balanced=False)):
    try:
        timed_ratios(**args, calibration=dict(fit, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

gated = dict(fit, support_s=[0, 0, 0], proportional=True)
del gated["fixed_per_epoch"]
z, = timed_ratios(**args, calibration=gated)["ratios"]
assert z.overlaps(q)
wide, = timed_ratios(**args, calibration=dict(gated, support_s=[0, ".0001", 0]))["ratios"]
assert wide.contains(q) and wide.contains(1.00006)
for bad in (dict(support_s=[0, 1, 0]), dict(proportional=False), dict(fixed_per_epoch=True)):
    try:
        timed_ratios(**args, calibration=dict(gated, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# Exactly log-linear gain keeps the same effective slope for any
# common translated exposure, even when the exposure itself is long.
shift = dict(gated, same_weights=True, translated_half_s=10)
common, = timed_ratios(**args, calibration=shift)["ratios"]
assert common.overlaps(z) and .9999 < common < 1.0001
for bad in (dict(same_weights=False), dict(translated_half_s=-1)):
    try:
        timed_ratios(**args, calibration=dict(shift, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
