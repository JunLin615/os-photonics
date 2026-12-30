"""Installed raw-count replay, including missing python-flint."""
from pathlib import Path
import json
import subprocess
import sys
from os_photonics.line_tagged_power import solve

request = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())
request["frame"]["constant_power_ratio"] = False
request.update(relative_limit=".01", matched_power_weights=True, independent_phase_monitor=True,
               calibration=dict(timestamps_s=[".45", ".95"], centers_s=[".45", ".95"],
                                anchors=[[0, "-.001", ".001"], [1, ".999", "1.001"]],
                                tolerance_s=".001", slope_range=[".9", "1.1"]))
result = solve(**request)
output = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.line_tagged_power"],
                                 text=True, input=json.dumps(request))
assert json.loads(output) == result
if "--minimal" in sys.argv:
    assert result == dict(status="missing_dependency", package="python-flint")
else:
    assert len(result["assignments"]) == 1 and result["assignments"][0]["order"] == [0, 1]
    assert "force_N" in result
    request["calibration"]["timestamps_s"].reverse()
    request["frame"]["phases"].reverse()
    flipped = solve(**request)
    assert flipped["assignments"][0]["order"] == [1, 0]
    assert result["force_N"] == flipped["force_N"]
