import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.ramp_read import solve

case = guide("ramp_read")["example"]
r = solve(**case)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.ramp_read"],
                              input=json.dumps(case).encode())
assert json.loads(cli) == r and r["bias_W"] == 0
assert abs(r["estimate_W"]-.0003) < 1e-18
assert solve(**dict(case, independent=False))["status"] == "unresolved"
state = case["states"][0]
cell = state["cells"][0]
# Contrast t^2 with t=(lambda-500)/2, means 1/6 and 1/2.
# Triangle-weighted second moment = 1/4 + 1/24.
state["curvature_per_nm2"] = .5
cell["falling"]["ports"] = [7, 5]
cell["rising"]["ports"] = [9, 3]
r = solve(**case)
assert abs(r["estimate_W"]-r["curvature_W"]-.001*7/24) < 1e-18
cell["rising"]["ports"] = [0, 0]
assert solve(**case)["status"] == "unresolved"
cell["rising"]["id"] = "F"
try:
    solve(**case)
except ValueError:
    pass
else:
    raise AssertionError("reused frame")
