import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.probe_counts import calibrate

args = guide("probe_counts")["example"]
out = calibrate(**args)
assert out["status"] == "outer_bound"
assert abs(complex(*out["probes"][0]["center"])-(.3-.4j)) < .001
assert json.loads(subprocess.check_output(
    [sys.executable, "-I", "-m", "os_photonics.probe_counts"],
    input=json.dumps(args), text=True)) == out
swapped = [v[2:]+v[:2] for v in args["counts"]]
assert abs(complex(*calibrate(**dict(args, counts=swapped))["probes"][0]["center"])-(.4-.3j)) < .001
conflict = [[2000000, 0, 1000000, 1000000]]*2
assert calibrate(**dict(args, counts=conflict))["status"] == "incompatible"
for name in ("stationary", "balanced", "unsaturated", "poisson", "orthonormal", "equal_dark"):
    try:
        calibrate(**dict(args, **{name: False}))
    except ValueError:
        continue
    raise AssertionError("unsupported count model")
