import json
import subprocess
import sys
from os_photonics.drift_read import solve

case = dict(source="synthetic", kind="synthetic", predictions=[[0]*4], observed=[0, 0, .5, 0],
            covariance=[[int(i==j) for i in range(4)] for j in range(4)], radius=.1, tolerance=1e-7,
            coefficients=[[1, 0], [0, 1], [0, 0], [0, 0]], reference_changes=[[]]*4,
            drift_coefficients=[[0, 0], [0, 0], [1, 0], [0, 1]])
r = solve(**case)
if r["status"] != "missing_dependency":
    assert r["status"] == "drift_required"
    assert solve(**dict(case, observed=[0, 0, .1, 0]))["status"] == "unresolved"
    assert solve(**dict(case, observed=[2, 0, 0, 0]))["status"] == "incompatible"
    assert solve(**dict(case, observed=[0]*4))["status"] == "stable_possible"
out = subprocess.check_output([sys.executable, "-m", "os_photonics.drift_read"], input=json.dumps(case).encode())
assert r == json.loads(out)
