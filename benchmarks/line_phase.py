"""Independent phase deviations across the monitored spectrum. #1110 comment 8232111263."""
from itertools import product
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_band import phase_cost, _value_slope

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import status
from line_cubic import rows


def sample(model, t, delta):
    center = _value_slope(model["coefficients_N"], t)[0]
    phase = arb(".1")+arb(".3")*t
    return (center+arb(0, model["remainder_N"]))*(phase+delta).cos()/phase.cos()


def study():
    for row in rows(include_basis=True):
        basis = row.pop("basis")
        s, x, p = [arb(row[k]) for k in ("s", "x", "p")]
        nominal = list(map(arb, row["result"]["force_N"]))
        for error in (".001", ".005", ".02"):
            checks = []
            for u, v in product((-arb(error), arb(error)), repeat=2):
                means = [p*sample(b, s, u)+(1-p)*sample(b, x, v) for b in basis]
                checks.append(dict(delta=[u, v], force_N=means, decision=status(means)))
            for mode in ("support", "rms"):
                rms = 1 if mode == "support" else str(row["result"]["limits"]["rms_limit"])
                costs = [phase_cost(coefficients_N=b["coefficients_N"], remainder_N=b["remainder_N"],
                                    max_offset_rad=".4", error_rad=error, rms_limit=rms)
                         for b in basis]
                ranges = [f+arb(0, r) for f, r in zip(nominal, costs)]
                covered = all(all(r.contains(t) for r, t in zip(ranges, c["force_N"])) for c in checks)
                yield dict(row, error_rad=error, mode=mode, checks=checks, ranges_N=ranges,
                           phase_covered=covered, decision=status(ranges))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
