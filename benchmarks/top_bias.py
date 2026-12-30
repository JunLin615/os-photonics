"""Separate deposition from the Cartesian stencil. #7 8236855317."""
from itertools import product
import json
from os_photonics.top_bias import split
from os_photonics.top_moment import response
from os_photonics.utilities import guide
from os_photonics.cooling_cells import deposit
from top_moment import study as network


def study():
    previous = {(r["held"], r["n"], r["method"], r["mode"]): r["physics_K"]
                for r in network()}
    case = guide("cooling_points")["example"]
    length, k = case["length_m"], case["conductivity_W_mK"]
    held = [[.327e-6, .453e-6, .389e-6], [.691e-6, .582e-6, .614e-6]]
    for hold, n, method in product((False, True), (8, 12, 16, 24, 32, 64, 128), ("linear", "cubic")):
        source = dict(points_m=held if hold else case["points_m"], power_W=case["power_W"])
        boxes = deposit(**source, length_m=length, cells=n, method=method)
        for mode in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 2)):
            base = dict(length_m=length, conductivity_W_mK=k, mode=mode)
            truth = response(**base, **source)
            row = split(**base, cells=n, points_m=boxes["points_m"], power_W=boxes["power_W"])
            raw = previous.get((hold, n, method, mode), row["discrete_K"])
            corrected = raw-row["leading_K"]
            yield dict(held=hold, n=n, method=method, mode=mode, physics=n <= 16,
                       reference_K=truth, raw_K=raw, corrected_K=corrected,
                       before=abs(raw-truth) <= 1e-12, after=abs(corrected-truth) <= 1e-12,
                       spread=abs(row["volumes_K"]-truth) <= 1e-12, **row)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
