"""Installed time tags, including the minimal-environment response."""
import json
from pathlib import Path
import sys
from os_photonics.line_segments import solve
from os_photonics.utilities import guide

entry = guide("line_segments")
assert entry["requires_python_packages"] == ["python-flint"] and not entry["requires_node"]
request = entry["example"]
assert request == json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())
out = solve(**request)
if sys.argv[1:] == ["--minimal"]:
    assert out == dict(status="missing_dependency", package="python-flint")
else:
    assert out["status"] == "opposite" and out["signs"] == [1, -1]
print(json.dumps(out, allow_nan=False))
