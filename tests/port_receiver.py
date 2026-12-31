"""Portable complex spectrum replay, matched metadata and missing coverage."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics.port_receiver import solve
from os_photonics.touchstone import solve as cascade
from os_photonics.utilities import guide

study = guide("port_receiver")["example"]
result = solve(**study)
assert result["covered_output_power"] == [0, 1]
assert result["output_power"] is None and result["uncovered_incident_power"] == 4
for changes in [dict(power_unit="W/m"), dict(channels=["R","L"]), dict(phase="exp(+iwt)"),
                dict(reference_planes_nm=[10,5000]), dict(lines=study["lines"]*2),
                dict(lines=[dict(frequency_Hz="193e12", incident=[[1,0]])])]:
    try:
        solve(**dict(study, **changes))
    except ValueError:
        pass
    else:
        raise AssertionError(changes)

root = Path(__file__).resolve().parents[1]
source = root/"examples"/"touchstone"
request = json.loads((source/"splice.json").read_text())
for c, name in zip(request["components"], ["input", "filter"]):
    c["text"] = (source/(name+".s2p")).read_bytes()
report = cascade(**request)
drive = json.loads((source/"drive.json").read_text())
out = solve(report=report, **drive)
assert out["incident_power"] == 5.25 and out["uncovered_incident_power"] == .25
assert abs(complex(*out["lines"][0]["outgoing"][1])-.48j/.94) < 1e-14
assert abs(complex(*out["lines"][2]["outgoing"][0])+.84/1.06) < 1e-14
covered = dict(drive, lines=drive["lines"][::2])
assert solve(report=report, **covered)["output_power"] == out["covered_output_power"]
assert solve(report=report, **dict(drive, lines=drive["lines"][1:2]))["covered_output_power"] is None
with TemporaryDirectory() as tmp:
    # Copy the consumer alone. No site-packages, solver package or Node on PATH.
    script = Path(tmp)/"receive.py"
    script.write_bytes((root/"os_photonics"/"port_receiver.py").read_bytes())
    path = Path(tmp)/"report.json"
    path.write_text(json.dumps(report))
    p = subprocess.run([sys.executable, "-I", "-S", script, path], cwd=tmp, env={"PATH":""},
                       input=json.dumps(drive), text=True, check=True, capture_output=True)
    assert json.loads(p.stdout) == out
