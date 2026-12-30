"""Validate adaptive projection on individual disks by independent fixed replay."""
from copy import deepcopy
from os_photonics.slit_counter import cycle
from os_photonics.utilities import guide

request = guide("slit_counter")["example"]
fixed = cycle(**request)
request["slit"]["residual_phases"] = 64
result = cycle(**request)
assert result["slit"]["receiver"]==fixed["slit"]["receiver"]
audit = result["slit"]["residual"]
plain = deepcopy(request)
del plain["slit"]["residual_phases"]
for row,w in zip(plain["slit"]["receiver"]["study"]["readings"],audit["weights"]):
    row["weight"] = w
replay = cycle(**plain)
for key in ("receiver","projection","shape_error"):
    assert replay["slit"][key]==audit[key]
# One shared raw-count projection does not cover adaptive weights.
del request["slit"]["axes"]
request["slit"]["shared_axes"] = False
try:
    cycle(**request)
except ValueError:
    pass
else:
    raise AssertionError("data-dependent selection without channel disks")
