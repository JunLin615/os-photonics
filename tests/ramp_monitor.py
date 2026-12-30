"""Scale constraints affect dark-corrected complementary counts."""
from os_photonics.ramp_dark import solve
from os_photonics.utilities import guide

case = guide("ramp_dark")["example"]
frames = list(case["states"][0]["cells"][0].values())
for frame in frames:
    frame["signal_mean"] = [10**6]*2
lo, hi = solve(**case)["difference_W"]
assert lo < .0003 < hi
frames[0]["signal_mean"] = [1, 2]
assert solve(**case)["status"] == "count_mismatch"
frames[0]["signal_mean"] = [1, 0]
try:
    solve(**case)
except ValueError:
    pass
else:
    raise AssertionError("reversed scale")

frames[0]["signal_mean"] = [10**6]*2
shared = solve(**case, share_calibration=True)
a, b = shared["difference_W"]
assert lo <= a <= .0003 <= b <= hi
assert shared["mode_interval"] == [-1., 1.]
