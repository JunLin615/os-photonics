"""Bracket reference-change limits with angular support planes. #7 8234918074."""
from itertools import permutations
import json
import numpy as np
from os_photonics.reference_change import bound
from os_photonics.drift_direction import compare
from probe_standards import WAVES, predictions, design


def bracket(case, panels):
    assert compare(**case)["training_distance"] > 2+1e-7
    args = case.copy()
    args.pop("training")
    p = args.pop("predictions")[0]

    def trial(r):
        return bound(**args, reference_error=r, panels=panels, support=True)

    lo, hi = .0005, .001
    left, right = trial(lo), trial(hi)
    if left["status"] != "separated" or right["status"] != "overlap":
        return dict(status="unresolved", left=left, right=right)
    for side in ("separated", "overlap"):
        a, b = lo, hi
        for _ in range(17):
            mid = (a+b)/2
            result = trial(mid)
            if side == "separated":
                if result["status"] == side:
                    a = lo = mid
                    left = result
                else:
                    b = mid
            elif result["status"] == side:
                b = hi = mid
                right = result
            else:
                a = mid
    z = np.array(right["first_factor"])
    e = np.r_[np.zeros(len(p)-2), right["first_reference"]]
    d = np.array(right["drift"])
    assert max(abs(z)) <= 1 and max(abs(e)) <= hi and abs(np.linalg.norm(d)-.25) < 1e-14
    x = p+args["coefficients"]@z+e+args["drift_coefficients"]@d
    y = p-args["coefficients"]@z-e
    center = x/2+y/2
    inverse = np.linalg.inv(args["covariance"])
    radii = [float(np.sqrt((v-center)@inverse@(v-center))) for v in (x, y)]
    assert lo <= hi and max(radii) < 1 and abs(2*max(radii)-right["upper"]) < 1e-10
    return dict(status="resolved" if hi-lo <= 1e-7 else "unresolved",
                bracket=[lo, hi], width=hi-lo, midpoint=center.tolist(), radii=radii,
                left=left, right=right)


if __name__ == "__main__":
    held = (460, 720, 900)
    lookup = {w: v for w, v in zip(WAVES+held, predictions(np.array(WAVES+held)).T)}
    for seq in permutations(held):
        case = design(lookup, seq, (400, 600), True)
        case["covariance"] *= .75
        for n in (4096, 8192):
            print(json.dumps(dict(sequence=seq, panels=n, **bracket(case, n)), allow_nan=False))
