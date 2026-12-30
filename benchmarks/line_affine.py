"""Affine nominal phase and moment bounds. #1110 comment 8232190690."""
from itertools import product
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import replay

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_band import status
from line_phase import sample
from line_cubic import rows


def study():
    for row in rows(include_basis=True):
        basis = row.pop("basis")
        s, x, p = [arb(row[k]) for k in ("s", "x", "p")]
        for error in (".001", ".005", ".02", ".04"):
            checks = []
            for u, v in product((-arb(error), arb(error)), repeat=2):
                means = [p*sample(b, s, u)+(1-p)*sample(b, x, v) for b in basis]
                checks.append(dict(delta=[u, v], force_N=means, decision=status(means)))
            frame = dict(row["frame"], extra_phase_rad=error)
            out = replay(basis=basis, **frame)
            ranges = list(map(arb, out["force_N"]))
            covered = all(all(r.contains(t) for r, t in zip(ranges, c["force_N"])) for c in checks)
            yield dict(row, frame=frame, result=out, checks=checks, phase_covered=covered,
                       error_rad=error, decision=out["status"])


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
