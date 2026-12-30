"""Shared clock contradiction, exact rate and ambiguous label handling."""
from fractions import Fraction as F
from os_photonics.line_tag_clock import clock_fit, combine

assert clock_fit([(0, 1, 1), (3, 5, 5)], [1, 2]) == (F(4, 3), 1)
assert clock_fit([(0, 0, 0), (0, 1, 1)], [1, 2]) is None
# Each later reading fits separately, but requires a different rate.
assert clock_fit([(0, 0, 0), (1, 1, 1), (2, 4, 4)], [1, 2]) is None
cal = dict(timestamps_s=[1, 0], centers_s=[0, 1], tolerance_s=0,
           anchors=[(0, 0, 0)], slope_range=[1, 1])
records = [dict(status="opposite", force_N=pair) for pair in (["1", "-1"], ["-1", "1"])]
args = dict(records=records, weights=[9, 1], floor_N=".01")
assert combine(**args, calibration=cal)["signs"] == [-1, 1]
ambiguous = combine(**args, calibration=dict(cal, tolerance_s=1))
assert len(ambiguous["assignments"]) == 2 and ambiguous["status"] == "unresolved"
assert combine(**args, calibration=dict(cal, timestamps_s=[0, 0]))["status"] == "incompatible"
