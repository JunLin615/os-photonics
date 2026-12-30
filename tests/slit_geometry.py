"""Fixed synthetic replay and independent amplitude and count failures."""
from copy import deepcopy
from pathlib import Path
import json
from os_photonics.slit_geometry import replay

case = json.loads((Path(__file__).resolve().parents[1]/"examples/slit_geometry.json").read_text())
result = replay(**case)
assert result["status"]=="within" and len(result["fields"])==80
assert result["visible"]["passed"]==2536 and result["annular"]["passed"]==336
for change,expected in ((dict(annular_gain=case["visible_gain"]),6),(dict(center_shift_deg=".01"),66)):
    out = replay(**dict(case,**change))
    failed = [r["id"] for r in out["fields"] if r["status"]=="outside"]
    print(change,len(failed))
    assert out["status"]=="outside" and len(failed)==expected
    assert out["visible"]==result["visible"] and out["annular"]==result["annular"]

tampered = deepcopy(case)
frame = tampered["exposures"][0]["scan"]["readings"][0]["S1"]
frame["counts"][0][0] = 0
out = replay(**tampered)
assert out["status"]=="outside" and out["fields"]==result["fields"]
assert out["visible"]["passed"]==2535
assert out["visible"]["issues"][0]["frame"]=="visible.0.0.S1.0.0"
for change in (dict(saturated=True),dict(counts=frame["counts"][:-1])):
    frame.update(saturated=False)
    frame.update(change)
    try:
        replay(**tampered)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted saturated or incomplete frame")
