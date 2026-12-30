"""Time-varying standard uncertainty on the frozen flat design. #7 8234885894."""
import json
from itertools import permutations
import numpy as np
from scipy.optimize import lsq_linear
from os_photonics.reference_change import bound
from os_photonics.drift_direction import compare
from probe_standards import WAVES, predictions, design


def study():
    held = (460, 720, 900)
    lookup = {w: v for w, v in zip(WAVES+held, predictions(np.array(WAVES+held)).T)}
    for sequence in permutations(held):
        args = design(lookup, sequence, (400, 600), True)
        args["covariance"] *= .75
        report = compare(**args)
        assert report["training_distance"] > 2+1e-7
        args.pop("training")
        p = args.pop("predictions")[0]
        b, h = args["coefficients"], args["drift_coefficients"]
        lam, v = np.linalg.eigh(args["covariance"])
        white = v.T/np.sqrt(lam)[:, None]
        for r in (0., .0005, .001, .002, .005):
            out = bound(**args, reference_error=r, panels=4096)
            delta = h@out["drift"]
            errors = np.r_[np.zeros(len(p)-2), out["first_reference"]]
            first = p+b@out["first_factor"]+errors+delta
            second = p-b@out["first_factor"]-errors
            mid = first/2+second/2
            matrix = np.column_stack((b, r*np.eye(len(p))[:, -2:]))
            fit = lsq_linear(white@matrix, -white@delta, bounds=(-2., 2.), method="bvls")
            assert fit.success
            distance = float(np.linalg.norm(fit.fun))
            assert out["lower"]-1e-7 <= distance <= out["upper"]+1e-7
            assert max(abs(2*np.linalg.norm(white@(x-mid))-out["upper"]) for x in (first, second)) < 1e-7
            yield dict(sequence=sequence, error=r, midpoint=mid.tolist(), check=distance, **out)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
