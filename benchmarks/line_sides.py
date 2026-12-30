"""Monitor the sign of wavelength displacement. #1110 comment 8233210760."""
from decimal import Decimal
from pathlib import Path
import json
import sys
from flint import arb, ctx
import numpy as np
from os_photonics.line_monitor import replay
sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_conditional import study


def compare():
    rng = np.random.default_rng(61542)
    dark = np.array([23., 31.])
    for row in study(include_basis=True):
        basis = row.pop("basis")
        if row["mode"] != "conditional" or abs(float(row["bias"])) != .05:
            continue
        s, x, p = (float(arb(row[k])) for k in ("s", "x", "p"))
        if row["error"] == 0 and row["bias"] == ".05":
            shots = {}
            for key, value in (("sign", p*s-(1-p)*s), ("absolute", p+(1-p)*abs(x)),
                               ("signed_second", p*s+(1-p)*x*abs(x))):
                means = dark+row["n"]*np.array([1+value, 1-value])/2
                shots[key] = dict(counts=rng.poisson(means).tolist(),
                                  dark_counts=rng.poisson(10*dark).tolist())
        sides = {k: dict(row["frame"]["linear"], **v) for k, v in shots.items()}
        for error in ("0", ".001", ".01"):
            b, e = Decimal(row["bias"]), Decimal(error)
            frame = dict(row["frame"], conditional_errors=None, sides=sides,
                         bias_range=[str(b-e), str(b+e)])
            out = replay(basis=basis, **frame)
            covered = "force_N" in out and all(arb(v).contains(t)
                                                for v, t in zip(out["force_N"], row["target_N"]))
            yield dict(row, frame=frame, mode=error, result=out, target_covered=covered)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
