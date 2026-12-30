"""Asymmetric conditional spectral holdouts. #1110 comment 8233150240."""
from pathlib import Path
from decimal import Decimal
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import replay
from os_photonics.line_band import _value_slope

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_cubic import rows


def integrate(row, basis, bias):
    s, x, p = (arb(row[k]) for k in ("s", "x", "p"))
    nodes = [arb.legendre_p_root(16, k, weight=True) for k in range(16)]

    def average(model, t):
        slope = 3*arb(bias)*(1 if t > 0 else -1)
        return sum(weight*(1+slope*u)*_value_slope(model["coefficients_N"], (3*t+u)/4)[0]
                   for u, weight in nodes)/2

    return [p*average(b, s)+(1-p)*average(b, x)+arb(0, b["remainder_N"]) for b in basis]


def study(include_basis=False):
    controls = {}
    for row in rows(include_basis=True):
        basis = row.pop("basis")
        for bias in (".005", "-.005", ".05", "-.05"):
            key = row["pair"], row["dispersion"], row["s"], bias
            if key not in controls:
                controls[key] = integrate(row, basis, bias)
            truth = controls[key]
            signs = [1 if v > arb("1e-28") else -1 if v < -arb("1e-28") else 0 for v in truth]
            e = abs(Decimal(bias))
            errors = [str(e), 0, str(e*Decimal(".6"))]
            for mode, bounds in (("symmetric", None), ("conditional", errors)):
                frame = dict(row["frame"], mixing_range=[".25"]*2, conditional_errors=bounds)
                out = replay(basis=basis, **frame)
                covered = "force_N" in out and all(arb(v).contains(t)
                                                    for v, t in zip(out["force_N"], truth))
                yield dict(row, **({"basis": basis} if include_basis else {}), frame=frame, result=out, mode=mode, bias=bias,
                           target_N=truth, target_covered=covered, target_signs=signs)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
