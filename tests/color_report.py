from copy import deepcopy
from fractions import Fraction as F
import json
import subprocess
import sys
from os_photonics.color_report import solve
from os_photonics.utilities import guide


case = guide("color_report")["example"]
for dual in (False, True):
    inputs = dict(case, dual=dual)
    row = solve(**inputs)
    assert row["status"] == "outer" and row["sign"] == "positive"
    lo, hi = map(F, row["difference_W"])
    assert lo <= F("2e-6") <= hi
    cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.color_report"],
                                  input=json.dumps(inputs), text=True)
    assert json.loads(cli) == row

del case["independent"]
assert solve(**case)["status"] == "unresolved"
case["independent"] = True
empty = deepcopy(case)
empty["colors"][0]["reference"]["ports"] = [200000000, 300000000]
assert solve(**empty)["status"] == "unresolved"
for key, value in (("id", "A0"), ("ports", [10**12+1, 0]), ("risk", 1e-14)):
    bad = deepcopy(case)
    if key == "risk":
        bad[key] = value
    else:
        bad["colors"][1]["reference"][key] = value
    try:
        solve(**bad)
    except ValueError:
        continue
    raise AssertionError(key)

bounded = dict(guide("color_report")["example"], shared_ratio=False, scale_gap=.0005)
result = solve(**bounded)
assert result["scale_gap"] == "1/2000"
lo,hi = map(F,result["difference_W"])
assert lo <= F("2e-6") <= hi
for invalid in (dict(shared_ratio=True),dict(scale_gap=-.01)):
    try:
        solve(**dict(bounded,**invalid))
    except ValueError:
        continue
    raise AssertionError
