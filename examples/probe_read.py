"""Replay drift against perturbed reference readings. #7 8234948557."""
from itertools import permutations, product
import json
import numpy as np
from scipy.optimize import lsq_linear
from os_photonics.drift_read import solve
from probe_standards import design, predictions, WAVES


def study(direction=None):
    rng = np.random.default_rng(616)
    held = (460, 720, 900)
    lookup = {w: v for w, v in zip(WAVES+held, predictions(np.array(WAVES+held)).T)}
    shifts = [[0., 0.]]+[[.25*np.cos(j*np.pi/4), .25*np.sin(j*np.pi/4)] for j in range(8)]
    for seq in permutations(held):
        args = design(lookup, seq, (400, 600), True)
        args.pop("training")
        args.pop("shift")
        args["covariance"] *= .75
        b, h = args["coefficients"], args["drift_coefficients"]
        e = np.eye(len(b))[:, -2:]*.0005
        root = np.linalg.cholesky(args["covariance"])
        lam, v = np.linalg.eigh(args["covariance"])
        white = v.T/np.sqrt(lam)[:, None]
        for i, shift in product(range(4), shifts):
            noise = (rng.normal(size=len(b)) if direction is None
                     else direction(root, b, h, e@[1., -1.]))
            y = (args["predictions"][i]+b@[.8, -.6]+h@shift+e@[1., -1.]
                 +root@noise*(.99/np.linalg.norm(noise)))
            for locked in (False, True):
                modes = e[:, :0] if locked else e
                r = solve(**args, observed=y, reference_changes=modes,
                          source="synthetic calibrated pairs", kind="synthetic")
                diff = 0.
                for row in r["records"]:
                    residual = y-args["predictions"][row["index"]]
                    for name in ("stable", "free"):
                        record = row[name]
                        matrix = np.column_stack((b, modes))
                        limits = np.ones(matrix.shape[1])
                        if name == "free":
                            matrix = np.column_stack((matrix, h))
                            limits = np.r_[limits, np.inf, np.inf]
                        ref = lsq_linear(white@matrix, white@residual, bounds=(-limits, limits),
                                         method="trf", tol=1e-13, max_iter=500)
                        replay = residual-b@record["initial"]-h@record["drift"]-modes@record["reference"]
                        diff = max(diff, abs(np.linalg.norm(ref.fun)-record["upper"]),
                                   abs(np.linalg.norm(white@replay)-record["upper"]))
                yield dict(sequence=seq, film=i, shift=shift, locked=locked, error=diff,
                           observed=y.tolist(), **r)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
