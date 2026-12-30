"""Retrospective transfer of endpoint residuals. #1110 comment 8235652607."""
import json
import sys
import numpy as np
from itertools import product
from jones_odd_voxel import reference, N, index, session, voxel, AXES, score
from voxel_jones import SHIFT, CAP


def train(worker, r, w, gradient):
    def material(p):
        return N+(index(p)-N)*(1+gradient*p[..., 2])

    def sites(p):
        return np.where(np.linalg.norm(p, axis=-1) >= .5, material(p), N)

    target, gap = reference(dict(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000),
                            material)
    for axis, x in AXES:
        previous = {}
        for n in (6, 7, 8):
            raw, _ = voxel(worker, n, axis, x, 3, -21, radius=r, wavelength=w, material=sites)
            for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                row = score(previous, n, axis, x, 3, -21, center, width, "direct",
                            raw, target, gap, gap, None)
                del row["j"]
                yield dict(row, radius_nm=r, wavelength_nm=w, gradient=gradient, heat_gap_W=gap)


def key(row):
    return (row["radius_nm"], row["wavelength_nm"], tuple(row["axis"]), tuple(row["transverse"]),
            row["n"], row["center_rad"], row["half_width_rad"])


def compare(records):
    grouped = {}
    for row in records:
        if row["method"] != "direct":
            continue
        group = grouped.setdefault(key(row), {})
        if row["gradient"] in group:
            raise ValueError("duplicate profile")
        group[row["gradient"]] = row
    if len(grouped) != 72:
        raise ValueError("expected 72 distinct geometry, grid, orientation and window cases")
    for group in grouped.values():
        if set(group) != {-.5, 0, .5, .75}:
            raise ValueError("expected three training gradients and the retrospective target")
        target = group[.75]
        reference = np.array(target["ref"])
        for name, weights in (("constant", {0: 1}), ("linear", {0: -.5, .5: 1.5}),
                              ("quadratic", {-.5: .375, 0: -1.25, .5: 1.875})):
            correction = sum(w*np.array(group[g]["residual"]) for g, w in weights.items())
            shift = np.array(target["shift"])+sum(
                abs(w)*np.array(group[g]["shift"]) for g, w in weights.items())
            gap = max(group[g]["heat_gap_W"] for g in [*weights, .75])
            pred = np.array(target["pred"])-correction
            error = pred-reference
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2]) & (pred[0] <= pred[1])
            signs = np.where(pred[0] > SHIFT, 1, np.where(pred[1] < -SHIFT, -1, 0))
            passed = resolved & np.all((abs(error) <= CAP) &
                                       (abs(error) <= .05*abs(reference)), axis=0)
            out = dict(target, method=name, pred=pred.tolist(), shift=shift.tolist(),
                       heat_gap_W=gap, correction=correction.tolist(), residual=error.tolist(),
                       resolved=resolved.tolist(), passed=passed.tolist(),
                       pred_sign=np.where(resolved, signs, 0).tolist())
            out["raw_grid_change"] = out.pop("grid_change")
            yield out


if __name__ == "__main__":
    if sys.argv[1:] == ["--compare"]:
        for record in compare(map(json.loads, sys.stdin)):
            print(json.dumps(record, allow_nan=False))
    elif sys.argv[1:]:
        sys.exit("expected --compare or no argument")
    else:
        with session() as worker:
            for geometry in ((142.08, 532), (169, 497)):
                for g in (-.5, 0, .5):
                    for record in train(worker, *geometry, g):
                        print(json.dumps(record, allow_nan=False), flush=True)
