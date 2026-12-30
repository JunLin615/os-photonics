"""Gate labels, declarations and averaging after individual phase recovery."""
import json
from pathlib import Path
from flint import arb
from os_photonics.line_force import prepare
from os_photonics.line_segments import replay

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())
args = dict(case["frame"], basis=prepare(**case["setup"]))
out = replay(**args)
assert out["status"] == "opposite" and out["signs"] == [1, -1]
reverse = replay(**dict(args, phases=args["phases"][::-1], weights=[1, 9]))
assert reverse["signs"] == out["signs"]
assert all(arb(a).overlaps(arb(b)) for a, b in zip(out["force_N"], reverse["force_N"]))
for bad in (dict(weights=[1]), dict(weights=[-1, 1]), dict(constant_power_ratio=False),
            dict(matched_force_weights=False)):
    try:
        replay(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
