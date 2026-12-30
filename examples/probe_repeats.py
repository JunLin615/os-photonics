"""Frozen replicate plans under exchangeable calibration errors. #7 8234793011."""
from itertools import combinations, product
import json
import numpy as np
from scipy.linalg import block_diag
from os_photonics.drift_direction import compare, repeated
from probe_drift_plan import predictions

WAVES = (400, 510, 565, 600, 810)
REPEATS = (1, 2, 4, 8, 16)


def corr(n, rho):
    i = np.arange(n)
    return rho**abs(i[:, None]-i)


def study(held):
    for train in [*combinations(WAVES, 3), WAVES]:
        n = len(train)
        waves = np.array(train+held)
        p = predictions(waves)
        b = np.column_stack((np.full(n+3, .05), .12*(waves-600)/300))
        c = block_diag(corr(n, .8), corr(3, -.6))*.01**2
        args = dict(shift=.25, radius=1., tolerance=1e-7)
        for r, s in product(REPEATS, repeat=2):
            indices = np.r_[np.tile(np.arange(n), r), np.tile(n+np.arange(3), s)]
            for rho in (0., .2, .5):
                cov = repeated(covariance=c, training=n, repeats=[r, s], shared=[rho]*2)
                report = compare(predictions=p, coefficients=b, covariance=cov, training=n, **args)
                full = block_diag(np.kron(corr(r, 0.)*(1-rho)+rho, c[:n, :n]),
                                  np.kron(corr(s, 0.)*(1-rho)+rho, c[n:, n:]))
                check = compare(predictions=p[:, indices], coefficients=b[indices],
                                covariance=full, training=n*r, **args)
                gap = max(abs(report[k]-check[k]) for k in ("drift_lower", "drift_upper", "training_distance"))
                if gap > 1e-7 or report["status"] != check["status"]:
                    raise ArithmeticError("mean reduction mismatch")
                score = min(report["drift_lower"], report["training_distance"])
                yield dict(train=train, held=held, repeats=[r, s], exposures=n*r+3*s, rho=rho,
                           score=score, gap=gap, status=report["status"])


if __name__ == "__main__":
    designs = list(study((460, 720, 900)))
    chosen = {}
    for rho in (0., .2, .5):
        eligible = [d for d in designs if d["rho"] == rho and d["status"] == "separated"]
        if eligible:
            chosen[rho] = min(eligible, key=lambda d: (d["exposures"], -d["score"]))
    for group in (designs, study((900, 460, 720))):
        for row in group:
            original = chosen.get(row["rho"])
            row["selected"] = original is not None and all(row[k] == original[k] for k in ("train", "repeats"))
            print(json.dumps(row, allow_nan=False))
