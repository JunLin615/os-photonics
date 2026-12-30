"""Fixed raw line observations and reporting limits."""
import json
from pathlib import Path
from os_photonics.line_force import prepare, replay

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_force.json").read_text())
basis = prepare(**case["setup"])
frames = case["frames"]
results = [replay(basis=basis, **frame) for frame in frames]
assert [r["signs"] for r in results] == [[0, 0], [1, -1], [0, 0], [1, 1]]
assert results[-1]["assumed_i"]["signs"] == [1, -1]
frame = frames[-1]
frame["power"]["counts"][0] = [0, 0]
assert replay(basis=basis, **frame)["reason"] == "power"
del frame["phase"]["matched_phase"]
try:
    replay(basis=basis, **frame)
except ValueError:
    pass
else:
    raise AssertionError("missing phase calibration")
