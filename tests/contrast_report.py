"""Installed finite-frame fit, malformed models and exhausted search."""
from copy import deepcopy
import json
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.contrast_report import solve

request = guide("contrast_report")["example"]
out = solve(**request)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.contrast_report"],
                              input=json.dumps(request), text=True)
assert json.loads(cli) == out
if out["status"] == "missing_dependency":
    assert out["package"] == "numpy"
else:
    assert out["status"] == "excluded"
    assert 2.999 <= out["fit"]["lower"] <= out["checked_upper"] <= 3.001
    for i in (0, 1):
        single = dict(request, keys=request["keys"][i:i+1], errors=request["errors"][i:i+1],
                      readings=[[r[i]] for r in request["readings"]],
                      samples=[[[v[i]] for v in row] for row in request["samples"]])
        assert solve(**single)["status"] == "compatible"
    good = dict(request, readings=[[.3e-24, .3e-29], [.1e-24, .1e-29]])
    assert solve(**good)["status"] == "compatible"
    assert solve(**dict(good, max_splits=0))["status"] == "unresolved"
    bad = deepcopy(request)
    bad["samples"][1][0][0] += 1e-25
    for case in (bad, dict(request, errors=[0., 1.]), dict(request, samples=[])):
        try:
            solve(**case)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input")
