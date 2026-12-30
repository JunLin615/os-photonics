"""Reflect the shell gradient and incident pair together. #1110 comment 8235742290."""
import json
import sys
import numpy as np
from jones_gradient import key, SHIFT, CAP


def reflect(bounds):
    a = np.array(bounds)
    a[:, 0] = -a[::-1, 0]
    return a


def compare(records):
    rows = {}
    for row in records:
        if row["method"] == "direct" and abs(row["gradient"]) == .75:
            tag = row["gradient"], key(row)
            if tag in rows:
                raise ValueError("duplicate window")
            rows[tag] = row
    if len(rows) != 144:
        raise ValueError("expected 72 window pairs")
    for (g, _), row in rows.items():
        if g < 0:
            continue
        other = rows[-g, key(dict(row, center_rad=np.pi-row["center_rad"]))]
        ref = np.array(row["ref"])
        direct = np.array(row["pred"])
        mirrored = reflect(other["pred"])
        ref_gap = np.max(abs(ref-reflect(other["ref"])), axis=0)
        voxel_gap = np.max(abs(direct-mirrored), axis=0)
        pred = (direct+mirrored)/2
        shift = np.maximum(row["shift"], other["shift"])
        heat = max(row["heat_gap_W"], other["heat_gap_W"])
        resolved = (shift <= SHIFT) & (heat <= SHIFT[2]) & (ref_gap <= SHIFT)
        error = pred-ref
        passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)
        sign = np.where(pred[0] > SHIFT, 1, np.where(pred[1] < -SHIFT, -1, 0))
        out = dict(row, method="pair", ref_gap=ref_gap.tolist(), voxel_gap=voxel_gap.tolist(),
                   ref_consistent=(ref_gap <= SHIFT).tolist(), voxel_consistent=(voxel_gap <= SHIFT).tolist(),
                   shift=shift.tolist(), heat_gap_W=heat, resolved=resolved.tolist(),
                   pred=pred.tolist(), pred_sign=np.where(resolved, sign, 0).tolist(),
                   residual=error.tolist(), passed=passed.tolist())
        out["direct_grid_change"] = out.pop("grid_change")
        yield out


if __name__ == "__main__":
    for record in compare(map(json.loads, sys.stdin)):
        print(json.dumps(record, allow_nan=False))
