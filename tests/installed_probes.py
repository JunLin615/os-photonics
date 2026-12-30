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

monitor = dict(unit=True, synchronous=True, paired_rotation=True, differential_rad=.0001,
               photons=10**6, counts=[[1000010, 1000010, 2000010, 10]]*2)
case = dict(args, monitor=monitor, phase_error_rad=0)
fit = calibrate(**case)
assert fit["status"] == "outer_bound"
assert abs(complex(*fit["probes"][0]["center"])-(.4+.3j)) < .001
assert fit["probes"][0]["pilot_half_rad"] > 0
assert json.loads(subprocess.check_output(
    [sys.executable, "-I", "-m", "os_photonics.probe_counts"],
    input=json.dumps(case), text=True)) == fit
for key in ("unit", "synchronous", "paired_rotation"):
    try:
        calibrate(**dict(case, monitor=dict(monitor, **{key: False})))
    except ValueError:
        continue
    raise AssertionError("unsupported monitor accepted")
bad = dict(monitor, counts=[[0]*4]*2)
assert calibrate(**dict(case, monitor=bad))["status"] == "incompatible"
assert calibrate(**dict(case, monitor=dict(bad, photons=1)))["status"] == "unresolved"
