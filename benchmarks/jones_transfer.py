"""Held continuous fields with only voxel-based calibrations. #1110 comment 8233684083."""
import json
import sys
import numpy as np
from os_photonics import session
from os_photonics.green_jones import mirror_quadratures
from os_photonics.jones_steps import force_sign
from voxel_jones import AXES, SHIFT, CAP, voxel
from winding_selection import project, reference
from jones_reflection import CASES, PARITY

STUDY = np.array([5e-29, 2e-34, 5e-19, 5e-19])


def predictions(worker, refs, axis, x):
    for n in (6, 7, 8):
        bg = {}
        base, _ = voxel(worker, n, axis, x, 0, 0, fields=bg)
        for j, angle in CASES:
            if n == 8 and j != 3:
                continue
            data = {}
            raw, _ = voxel(worker, n, axis, x, j, angle, fields=data)
            delta, _ = project(data, bg, j, False)
            allowed = refs[0][0]+delta
            for name, values in (("matched", raw-base+refs[0][0]), ("allowed", allowed),
                                 ("mirror", [mirror_quadratures(t, PARITY) for t in allowed])):
                yield n, j, name, values


def compare(row, fine, uncertainty):
    force, *others = row["channels"]
    if force["quantity"] != "axial_N":
        raise ValueError("expected force first")
    channels = [dict(r, values=fine[:, k].tolist(), errors=[float(uncertainty[k])]*4)
                for k, r in enumerate(others, 1)]
    fit = force_sign(source="voxel calibration", channels=channels, depth=32,
                     resolution_N=float(SHIFT[0]), force_values=fine[:, 0].tolist(),
                     force_errors=[float(uncertainty[0])]*4)
    truth = force["observations"][0][1]
    sign = 1 if truth > SHIFT[0] else -1 if truth < -SHIFT[0] else 0
    return dict(first_rad=row["first_rad"], truth_N=truth, truth_sign=sign, fit=fit)


def trial(worker, rows):
    refs, gaps = reference(CASES)
    for axis, x in AXES:
        for n, j, name, (low, fine) in predictions(worker, refs, axis, x):
            truth, heat_gap = refs[j]
            shift = np.maximum(abs(fine-low), abs(truth[0]-truth[1])).max(axis=0)
            if (not np.all(shift <= SHIFT) or max(gaps[j]) > SHIFT[3]
                    or max(heat_gap, refs[0][1]) > SHIFT[2]):
                raise ArithmeticError("unresolved numerical reference")
            error = abs(fine-truth[1]).max(axis=0)
            for label, amount in (("shift", SHIFT), ("cap", CAP), ("study", STUDY)):
                results = [compare(r, fine, amount) for r in rows if r["j"] == j]
                yield dict(axis=axis, transverse=x, n=n, j=j, method=name, budget=label,
                           calibration=fine.tolist(), max_error=error.tolist(),
                           shift=shift.tolist(), covered=(error <= amount).tolist(),
                           results=results)


if __name__ == "__main__":
    held = [row for row in map(json.loads, sys.stdin)
            if not row["swap"] and row["scale"] == 1 and row["depth"] == 32]
    if sorted((r["j"], r["first_rad"]) for r in held) != sorted(
            (j, p) for j, _ in CASES for p in (.37, 1.61)):
        raise ValueError("expected the six original jones_steps holdouts")
    with session() as worker:
        for out in trial(worker, held):
            print(json.dumps(out, allow_nan=False), flush=True)
