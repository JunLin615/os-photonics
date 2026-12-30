"""Installed JSON replay and deliberately mismatched force and resolution."""
import json
import subprocess
import sys

from os_photonics.graded_increment import compare, assess
from os_photonics.utilities import guide

page = guide("graded_increment")
assert page["requires_node"] and page["requires_python_packages"] == ["numpy", "scipy"]
q = page["example"]
report = compare(**q)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.graded_increment"],
                              input=json.dumps(q), text=True)
assert json.loads(cli) == json.loads(json.dumps(report))
if report["status"] == "missing_dependency":
    assert report["package"] in ("numpy", "scipy")
    sys.exit()
assert report["status"] == "computed"
row, = report["rows"]
assert row["increment"]["passed"] == [True, True, False, True]
assert not row["increment"]["joint"]
target = row["target"]
kwargs = dict(caps=q["caps"], resolution=q["resolution"], relative=q["relative"])
assert assess(target, target, **kwargs)["joint"]
for sign, expected in ((-1, False), (0, None)):
    altered = [[sign*a, b, c, d] for a, b, c, d in target]
    test = assess(altered, target, **kwargs)
    assert test["same_sign"][0] is expected and not test["passed"][0]
result = assess(target, target, components=[[[0]*4, [1]*4]], **kwargs)
assert not any(result["resolved"])
