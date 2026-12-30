"""Closed-form zero and strict sign distinction."""
from fractions import Fraction as F
from os_photonics.ramp_floor import alternative, zero_bracket

case = dict(plus_shares=[".6", ".6"], mode_amplitude=0, sign=1, baseline_limit=2)
assert alternative(**case, half_width=".1")["minimum_contrast"] == 0
a, b = zero_bracket(**case, upper=".15", tolerance="1e-12")
assert a < F(".1") <= b and b-a <= F("1e-12")
for bad in [dict(half_width=".2"), dict(half_width=0, sign=0)]:
    try:
        alternative(**dict(case, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# At the positive mode endpoint the sample scale alone can force an exact tie.
args = dict(plus_shares=[".65", ".351"], mode_amplitude=".12", sign=1,
            baseline_limit="1.02", half_width=".002", sample_radius=".001")
assert alternative(**args)["minimum_contrast"] == 0
assert alternative(**args, reference_radius=".001")["minimum_contrast"] > 0
