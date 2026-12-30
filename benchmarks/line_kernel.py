"""Calibrated spectral spreading and phase perturbations. #1110 comment 8233065241."""
from pathlib import Path
from decimal import Decimal
import json
import sys
from flint import arb, ctx
from os_photonics.line_monitor import replay

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_phase import sample
from line_cubic import rows


def integrate(row, basis, eps, delta, n):
    data = []
    s, x, p = (arb(row[k]) for k in ("s", "x", "p"))
    q = arb(eps)
    nodes = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]
    for b in basis:
        def average(t):
            return sum(weight*sample(b, (1-q)*t+q*u, arb(delta)) for u, weight in nodes)/2

        data.append(p*average(s)+(1-p)*average(x))
    return data


def study():
    controls = {}
    for row in rows(include_basis=True):
        basis = row.pop("basis")
        for eps in (".002", ".05", ".25"):
            key = row["pair"], row["dispersion"], row["s"], eps
            if key not in controls:
                controls[key] = {d: [integrate(row, basis, eps, d, n) for n in (16, 32)]
                                 for d in ("0", "-.005", ".005")}
            for tolerance in ("0", ".001", ".01"):
                q, e = Decimal(eps), Decimal(tolerance)
                bounds = [str(max(0, q-e)), str(min(1, q+e))]
                for error in ("0", ".005"):
                    frame = dict(row["frame"], mixing_range=bounds, extra_phase_rad=error)
                    out = replay(basis=basis, **frame)
                    checks = []
                    for d, (coarse, fine) in controls[key].items():
                        if error == "0" and d != "0":
                            continue
                        signs = [1 if v > arb("1e-28") else -1 if v < -arb("1e-28") else 0
                                 for v in fine]
                        covered = "force_N" in out and all(arb(v).contains(t)
                                                           for v, t in zip(out["force_N"], fine))
                        checks.append(dict(delta=d, coarse=coarse, fine=fine, signs=signs,
                                           covered=covered, overlap=all(x.overlaps(y)
                                                                       for x, y in zip(coarse, fine))))
                    yield dict(row, frame=frame, result=out, checks=checks, eps=eps,
                               tolerance=tolerance, phase_error=error)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
