"""Installed D510 replay and invariance checks."""
from fractions import Fraction as F
import json
import subprocess
import sys
from os_photonics.plate_report import solve
from os_photonics.utilities import guide

case = guide("plate_report")["example"]
report = solve(**case)
raw = subprocess.check_output([sys.executable,"-I","-m","os_photonics.plate_report"],
                              input=json.dumps(case).encode())
assert json.loads(raw) == report
if report["status"] != "missing_dependency":
    assert report["nominal_left_W"] == "1/2000"
    assert .21627 < F(report["safe"]["radius"]) < F(report["violation"]["radius"]) < .21635
    flipped = [dict(line,power_W="1/3") for line in reversed(case["lines"])]
    changed = solve(**dict(case,lines=flipped))
    for key in ("safe","violation"):
        assert changed[key]["radius"] == report[key]["radius"]
        assert dict(zip(changed["line_order"],changed[key]["left"])) == dict(
            zip(report["line_order"],report[key]["left"]))
    assert solve(**dict(case,target="650"))["status"] == "nominal_excluded"
