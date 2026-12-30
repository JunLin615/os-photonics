from math import log
from os_photonics.step_ambiguity import contrast


def run(a, b, amp=1):
    return contrast(tau_s=a, alternative_s=b, amplitude_K=amp)


row = run(1, 2)
assert row["offset_K"] == -.125 and row["peak_s"] == 2*log(2)
assert row["shared_halfwidth_K"] == .0625
assert run(2, 1, -1) == row
assert run(2, 2)["shared_halfwidth_K"] == 0
assert run(1, 1+1e-14)["shared_halfwidth_K"] > 0
for bad in (True, -1, float("nan"), 0):
    try:
        run(1, bad)
    except ValueError:
        continue
    raise AssertionError
