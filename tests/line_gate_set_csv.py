"""Installed CSV to raw gate CLI and API. #1110 comment 8236247092."""
from pathlib import Path
import json
import subprocess
import sys
from os_photonics.line_gate_csv import read_gates
from os_photonics.line_gate_set import solve

root = Path(__file__).resolve().parents[1]/"examples"
template = json.loads((root/"line_gate_template.json").read_text())
for phase in template["frame"]["phases"]:
    phase["direction_only"] = True
template.update(label_alpha=.001, dark=5, independent_schedule=True,
                whole_records=True, independent_arms=True, pair_error_ppm=10)


def load(ids):
    return read_gates(root/"line_gate.csv", template=template,
                      gate_ids=ids, instrument="synthetic balanced receiver")["request"]


request = load(["early", "late"])
out = solve(**request)
raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.line_gate_set"],
                              text=True, input=json.dumps(request))
assert json.loads(raw) == out
if "--minimal" in sys.argv:
    assert out == dict(status="missing_dependency", package="python-flint")
else:
    reverse = solve(**load(["late", "early"]))
    assert out["orders"] == [[0, 1]] and reverse["orders"] == [[1, 0]]
    assert out["force_N"] == reverse["force_N"]
    assert out["fits"][0]["0"] == reverse["fits"][0]["1"]
    try:
        solve(**dict(request, independent_schedule=False))
    except ValueError:
        pass
    else:
        raise AssertionError("missing independent schedule")
