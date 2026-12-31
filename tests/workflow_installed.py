"""Cross-model examples in an installed environment with optional peers."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable, "-BI", "-m", "os_photonics.workflow"]


def run(name):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw) == workflow.example(name)
    result = json.loads(subprocess.check_output(cmd,input=raw))
    print(name, result["executed"], result["peak_spool_bytes"])
    return result["results"]


split = run("splitter")
assert split["status"] == "solved" and split["received"][2] == [0,0]
assert all(abs(p-.0003125)<1e-14 for p in split["screens"][0]["outgoing_W"])
hot = run("hot")
assert hot["status"] == "pass" and not hot["violations"]
assert hot["hot"]["reports"]["base"]["calibration"] == "retained"
gate = run("gate")
assert gate["contour"]["converged"] and min(gate["cell_dissipated_J"]) > 0
assert gate["lines"][0]["status"] == "outside_common_band"
for line in gate["lines"][1:]:
    assert line["status"] == "computed"
    assert max(abs(complex(*z)) for z in line["pulse_minus_window"].values()) < 1e-8
