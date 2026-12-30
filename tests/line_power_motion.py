"""Sine-power covariance and required measurement declarations."""
import json
from pathlib import Path
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_power_motion import analyze, factor
from os_photonics.line_segments import replay

with ctx.workprec(224):
    for d in map(arb, ["0", ".0001", ".1", "1"]):
        a, b = (1+d).sqrt(), (1-d).sqrt()
        for x, y in [(1, 1), (-1, 1), (1, -1), (0, -1)]:
            assert factor(arb(x+y)/2, d).overlaps((a*x+b*y)/2)

case = json.loads((Path(__file__).resolve().parents[1]/"examples/line_segments.json").read_text())
basis = prepare(**case["setup"])
constant = replay(**case["frame"], basis=basis)
args = dict(basis=basis, frame=dict(case["frame"], constant_power_ratio=False),
            matched_power_weights=True, independent_phase_monitor=True, relative_limit="0")
out = analyze(**args)
assert out["signs"] == constant["signs"] and "gates" not in out
assert all(arb(x).overlaps(arb(y)) for x, y in zip(out["force_N"], constant["force_N"]))
for bad in [dict(frame=case["frame"]), dict(matched_power_weights=False), dict(relative_limit="1.1"),
            dict(independent_phase_monitor=False)]:
    try:
        analyze(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)
