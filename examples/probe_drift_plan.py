"""Stable versus drifting joint response sets. #7 8233391442."""
from itertools import combinations, product
import json
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import lsq_linear
from os_photonics import solve
from os_photonics.drift_plan import compare
from probe_correlation import airy, reading


def predictions(waves):
    stacks = [dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in (150, 300, 450, 600)]
    out = solve([dict(task="film", **stack, **reading(int(wave))["samples"][0])
                 for stack in stacks for wave in waves])
    return np.array([r["result"]["R"] for r in out]).reshape(4, -1)


def audit(args, waves, report):
    ref = airy(waves[:, None], np.arange(1, 5)*150).T
    error = 0.
    for stage, n in (("training", 2), ("drift", 5)):
        matrix = args["covariance"][:n, :n]
        lam, v = np.linalg.eigh(matrix)
        white = v.T/np.sqrt(lam)[:, None]
        col = args["coefficients"][:n]
        for r in report[stage]["rows"]:
            i, j = r["pair"]
            x, y = ref[i, :n].copy(), ref[j, :n].copy()
            x[2:] += r["shift"]*col[2:]
            fit = lsq_linear(white@np.stack((col, -col), axis=1), white@(y-x),
                             bounds=(-1., 1.), method="bvls")
            assert fit.success
            gap = abs(np.linalg.norm(fit.fun)-r["distance"])
            for center, factor in zip((x, y), r["factors"]):
                assert abs(factor) <= 1
                radius = np.linalg.norm(white@(center+factor*col-r["midpoint"]))
                gap = max(gap, abs(2*radius-r["distance"]))
            error = max(error, gap)
    assert error < 1e-7
    return error


def study():
    def corr(n, rho):
        i = np.arange(n)
        return rho**abs(i[:, None]-i)

    matrix = block_diag(corr(2, .8), corr(3, -.6))*.01**2
    for train in combinations([400, 510, 565, 600, 810], 2):
        waves = np.array([*train, 460, 720, 900])
        p = predictions(waves)
        for linear, shift in product((False, True), (.25, .5)):
            b = .12*(waves-600)/300 if linear else np.full(5, .05)
            args = dict(predictions=p, covariance=matrix, coefficients=b, training=2,
                        shifts=[-shift, shift], radius=1., tolerance=1e-7)
            r = compare(**args)
            yield dict(train=train, linear=linear, shift=shift, error=audit(args, waves, r),
                       request={k: v.tolist() if isinstance(v, np.ndarray) else v for k, v in args.items()},
                       **r)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
