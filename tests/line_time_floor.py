"""Known affine force crossings for changing target durations."""
from pathlib import Path
import sys
from flint import arb, ctx, fmpq
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
from line_time_floor import critical

with ctx.workprec(224):
    for s in (-1, 1):
        entry = critical(arb(s*5), arb(-s*5), arb(1))
        assert entry["nominal_sign"] == s
        assert entry["loss"]["time_s"].contains(fmpq(3, 20))
        assert entry["reversal"]["time_s"].contains(fmpq(1, 4))
    assert critical(arb(2), arb(3), arb(1))["loss"] is None
    assert critical(arb(2), arb(0), arb(1))["reversal"] is None
    assert critical(arb(1), arb(-9), arb(1))["status"] == "nominal_unresolved"
