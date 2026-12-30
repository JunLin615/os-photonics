"""Reference gain calibration against a known ratio."""
from os_photonics.standing_lines import referenced_ratios

light = [[100000000000, 110000000000]]
blank = [[0, 0]]
ref = dict(counts=[light]*16, dark_counts=[blank]*16, stable_gain=True, ratio_error=0)
args = dict(counts=light, dark_counts=blank, reference=ref, contrast=True, stable_dark=True,
            independent_poisson=True, equal_exposure=True, simultaneous=True,
            unsaturated=True, power_calibrated=True, alpha=".005", efficiency_error=".1")
p, = referenced_ratios(**args)["ratios"]
assert p.contains(1) and .9999 < p < 1.0001
assert referenced_ratios(**dict(args, efficiency_error=".001"))["status"] == "incompatible"
for bad in (dict(stable_gain=False), dict(dark_counts=[]), dict(ratio_error=1)):
    try:
        referenced_ratios(**dict(args, reference=dict(ref, **bad)))
    except ValueError:
        continue
    raise AssertionError(bad)

# An unknown 2:1 input split cancels under exact arm interchange.
swapped = dict(stable_gain=True, reciprocity_error=0, counts=[[[100000000000, 220000000000]]],
               dark_counts=[blank], swapped_counts=[[[200000000000, 110000000000]]],
               swapped_dark_counts=[blank])
pair, = referenced_ratios(**dict(args, reference=swapped))["ratios"]
assert pair.contains(1) and .9999 < pair < 1.0001
try:
    referenced_ratios(**dict(args, reference=dict(swapped, ratio_error=0)))
except ValueError:
    pass
else:
    raise AssertionError("ambiguous reference model")

# The swapped source is half as bright after interchange.
reversal = dict(stable_gain=True, exact_exchange=True, counts=swapped["counts"],
                dark_counts=[blank], swapped_counts=[[[100000000000, 55000000000]]],
                swapped_dark_counts=[blank])
for settings in [dict(method="paired"), dict(method="weighted", brightness=[".5"], brightness_error=0)]:
    q, = referenced_ratios(**dict(args, reference=dict(reversal, **settings)))["ratios"]
    assert q.contains(1) and .9999 < q < 1.0001

# A 1% brightness error in a nearly balanced reference need not
# produce a 1% gain error. Equal original arms cancel it exactly.
equal = dict(stable_gain=True, exact_exchange=True, counts=[light], dark_counts=[blank],
             swapped_counts=[[[101000000000, 111100000000]]], swapped_dark_counts=[blank],
             brightness=[1], brightness_error=".01")
bounds = []
for method in ("weighted", "split_bound"):
    q, = referenced_ratios(**dict(args, efficiency_error=".05",
                                   reference=dict(equal, method=method)))["ratios"]
    assert q.contains(1)
    bounds.append(q)
assert bounds[1].rad() < bounds[0].rad()/5
