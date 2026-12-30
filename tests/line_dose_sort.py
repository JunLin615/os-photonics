"""Equal-dose fallback and one high-dose record arriving second."""
import json
from pathlib import Path
from flint import arb
from os_photonics.line_gate_dose import sorted_replay

frame = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())["frame"]
basis = [[(arb(0), arb(1))]*2]*2
args = dict(basis=basis, dark=5, label_alpha=.001, independent_arms=True, independent_schedule=True,
            whole_records=True)
gates = [dict(p, pilot_photons=p["photons"]) for p in frame["phases"]]
raw = [dict(p, counts=q["counts"], pilot_counts=q["pilot_counts"]) for p, q in zip(gates, gates[::-1])]
out = sorted_replay(**args, frame=dict(frame, phases=raw))
assert [c["order"] for c in out["candidates"]] == [[1, 0]]
same = [dict(p, photons=10**9, pilot_photons=10**9) for p in gates]
assert len(sorted_replay(**args, frame=dict(frame, phases=same))["candidates"]) == 2
try:
    sorted_replay(**dict(args, whole_records=False), frame=dict(frame, phases=gates))
except ValueError:
    pass
else:
    raise AssertionError("require a whole-record swap")
