"""Whole-gate dose uncertainty requires scale-independent phase inference."""
import json
from pathlib import Path
from flint import arb
from os_photonics.line_gate_set import analyze

frame = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())["frame"]
basis = [[(arb(0), arb(1))]*2]*2
args = dict(basis=basis, dark=5, label_alpha=.001, independent_arms=True, independent_schedule=True,
            whole_records=True, pair_error_ppm=10)
try:
    analyze(**args, frame=frame)
except ValueError:
    pass
else:
    raise AssertionError("missing direction-only declaration")
gates = [dict(p, direction_only=True) for p in frame["phases"]]
out = analyze(**args, frame=dict(frame, phases=gates))
assert out["orders"] == [[0, 1]] and "force_N" in out
equal = [dict(p, photons=10**9, pilot_photons=10**9) for p in gates]
assert len(analyze(**args, frame=dict(frame, phases=equal))["orders"]) == 2
