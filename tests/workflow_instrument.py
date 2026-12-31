"""Synthetic single-pixel ideal relay from hot design to a native oblique PBS."""
import json
import math
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable, "-BI", "-m", "os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","instrument"])
assert json.loads(raw) == workflow.example("instrument")
report = json.loads(subprocess.check_output(cmd, input=raw))
assert report["status"] == "completed"
y = report["results"]
assert y["design"] == "local_candidates" and y["qualification"] == "pass" and not y["violations"]
assert y["fits"]["nominal"]["terminated"]
assert y["on"]["temperature_K"][0] > y["cool"]["temperature_K"][0] > 300
for name in ("on","cool"):
    item = y[name]
    field = item["field"]
    assert field["status"] == "solved" and field["absorbed_W"] is None
    assert field["windows"][2]["intercepted_W"] == 0
    # Independent axial radiation factor with oblique pixel projection.
    powers = [abs(complex(*x))**2 for x in item["transmitted_sqrt_W"]]
    assert math.isclose(field["net_drive_W"],sum(powers),rel_tol=1e-13)
    factor = .8*(300**2/(600*10000))**2
    for p, q in zip(powers,field["screens"][0]["outgoing_W"]):
        assert math.isclose(p*factor,q,rel_tol=1e-12)
    print(name,item["time_s"],item["temperature_K"],field["net_drive_W"],
          field["screens"][0]["outgoing_W"],field["windows"][1]["intercepted_W"])
