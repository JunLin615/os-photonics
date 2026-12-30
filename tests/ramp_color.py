"""Opposite gain coefficients at fixed common baseline."""
from os_photonics.ramp_dark import solve
from os_photonics.utilities import guide

case = guide("ramp_dark")["example"]
mode = dict(falling=.12, rising=-.12)
coarse = solve(**case, gain_mode=mode)
fine = solve(**case, gain_mode=mode, panels=32)
lo, hi = coarse["difference_W"]
a, b = fine["difference_W"]
assert lo < a <= .0003 <= b < hi
for bad in [dict(falling=.12), dict(falling=1.1, rising=0)]:
    try:
        solve(**case, gain_mode=bad)
    except ValueError:
        continue
    raise AssertionError(bad)
