"""Three measured moments without a center gap. #1110 comment 8233380228."""
from pathlib import Path
from decimal import Decimal
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import replay
sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_conditional import study


def compare():
    for row in study(include_basis=True):
        basis = row.pop("basis")
        if row["mode"] != "conditional" or abs(float(row["bias"])) != .05:
            continue
        yield row
        s, x, p = (arb(row[k]) for k in ("s", "x", "p"))
        bounds = [str(Decimal(row["bias"])+Decimal(e)) for e in ("-.001", ".001")]
        frame = dict(row["frame"], conditional_errors=None, bias_range=bounds)
        out = replay(basis=basis, **frame)
        truth = [p*s**(j+1)-(1-p)*s*x**j for j in range(3)]
        sides = out.get("implied_sides", {})
        moments = len(sides) == 3 and all(lo <= v <= hi for (lo, hi), v in zip(sides.values(), truth))
        covered = "force_N" in out and all(arb(v).contains(t)
                                            for v, t in zip(out["force_N"], row["target_N"]))
        yield dict(row, frame=frame, mode="dual", result=out, sides_covered=moments,
                   target_covered=covered)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
