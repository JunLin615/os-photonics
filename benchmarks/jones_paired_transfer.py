"""Retrospective hard-error transfer. #1110 comment 8234471224."""
from itertools import product
import json
import sys
import numpy as np
from voxel_jones import SHIFT


def key(r):
    return (r["n"], tuple(r["axis"]), tuple(r["transverse"]), tuple(r["beta"]),
            tuple(r["radial"]), r["center_rad"], r["half_width_rad"])


def compare(rows, method):
    def select(r, w):
        group = [v for v in rows if v["method"] == method
                 and (v["radius_nm"], v["wavelength_nm"]) == (r, w)]
        if len(group) != 72 or len(set(map(key, group))) != 72:
            raise ValueError("need 72 distinct windows for this method and geometry")
        return group

    train = select(142.08, 532)
    held = select(161, 488)
    if set(map(key, train)) != set(map(key, held)):
        raise ValueError("mismatched training and held windows")
    peak = np.max(np.abs([r["residual"] for r in train]), axis=(0, 1))
    area = (161/142.08)**2*np.array([1, 488/532, 1, 1])
    scales = dict(fixed=np.ones(4), area=area, size=area*(161*532/(142.08*488))**2)
    for row, (model, factor) in product(held, scales.items()):
        budget = peak*factor
        covered = (np.abs(row["residual"]) <= budget).all(axis=0)
        lo, hi = np.array(row["pred"])
        direction = np.where(lo-budget > SHIFT, 1, np.where(hi+budget < -SHIFT, -1, 0))
        direction = np.where(row["resolved"], direction, 0)
        yield dict(row, model=model, training_peak=peak.tolist(), budget=budget.tolist(),
                   covered=covered.tolist(), budget_sign=direction.tolist())


if __name__ == "__main__":
    records = list(map(json.loads, sys.stdin))
    for name in ("direct", "radial", "hybrid", "mirror"):
        for result in compare(records, name):
            print(json.dumps(result, allow_nan=False))
