"""Continuous holdout after monitoring spectral twins. #1110 comment 8232993056."""
from functools import lru_cache
from pathlib import Path
from decimal import Decimal
import json
import sys
from flint import arb, ctx
import numpy as np
from os_photonics.line_monitor import replay

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_cubic import rows


def study():
    nodes, weights = np.polynomial.legendre.leggauss(8)

    @lru_cache(None)
    def integrate(pair, dispersion, s, eps):
        x, p = float(arb(row["x"])), float(arb(row["p"]))
        data = []
        for b in basis:
            c = list(map(float, b["coefficients_N"]))
            def average(t):
                u = (1-float(eps))*t+float(eps)*nodes
                return weights@np.polynomial.chebyshev.chebval(u, c)/2
            value = p*average(s)+(1-p)*average(x)
            data.append(arb(value, b["remainder_N"]))
        return data

    for row in rows(include_basis=True):
        basis = row.pop("basis")
        for eps in (".002", ".05", ".25"):
            truth = integrate(row["pair"], row["dispersion"], row["s"], eps)
            distance = str(Decimal(eps)*Decimal(".61848"))
            for mode, frame in (("unchanged", row["frame"]),
                                ("transport", dict(row["frame"], normalized_distance=distance))):
                out = replay(basis=basis, **frame)
                signs = [1 if v > arb("1e-28") else -1 if v < -arb("1e-28") else 0 for v in truth]
                covered = "force_N" in out and all(arb(v).contains(t)
                                                    for v, t in zip(out["force_N"], truth))
                yield dict(row, frame=frame, eps=eps, mode=mode, result=out, target_N=truth,
                           target_signs=signs, target_covered=covered)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
