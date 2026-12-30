from os_photonics.utilities import guide
from os_photonics.ramp_dark import solve
import json
import subprocess
import sys

case = guide("ramp_read")["example"]
del case["equal_gain"], case["dark_free"]
case.update(linear_poisson=True, gain_ratio=[1.09, 1.11], dark_factor=[.95, 1.05])
for key, frame in case["states"][0]["cells"][0].items():
    frame.update(ports=[1450000, 825000],
                 dark=dict(id="off-"+key, duration_ratio=4, ports=[2800000, 2000000]))
r = solve(**case)
out = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.ramp_dark"],
                              input=json.dumps(case).encode())
assert r == json.loads(out)
lo, hi = r["difference_W"]
assert 0 < lo <= .0003 <= hi
assert solve(**dict(case, dark_factor=[1, 1]))["difference_W"][0] > .0003
assert solve(**case, panels=8)["difference_W"] == [lo, hi]
frame["ports"] = [0, 0]
assert solve(**case)["status"] == "unresolved"
