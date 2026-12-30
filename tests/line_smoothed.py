"""Check the threshold interpolation in reciprocal response width."""
from fractions import Fraction as F
from pathlib import Path
import sys
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
from line_smoothed import first_crossing

with ctx.workprec(224):
    def check(a, b):
        return first_crossing(F(1, 4), F(1, 2), [arb(3), arb(-5)], [arb(a), arb(b)], arb(1))

    assert check(2, -2)["status"] == "inside"
    assert check(1, -2)["status"] == "unresolved"
    assert check(-1, -2)["half_width"].contains(arb("1/3"))
    assert check(-1, 11)["half_width"].contains(arb("2/7"))
