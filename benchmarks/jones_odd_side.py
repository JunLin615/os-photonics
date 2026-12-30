"""Threefold field subtraction for the polar-gradient shell. #1110 comment 8235689581."""
import json
import sys
import numpy as np
from jones_odd import models, polar_index, GAIN, N
from jones_paired_voxel import center_rows, sidebands, session, voxel, AXES, SHIFT, CAP, phase_bounds


def trial(worker, r, w, rows, *, axes=AXES):
    base = dict(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000)
    center = []
    for i in (0, 1):
        _, channels = next(models(base, i))
        center.extend(center_rows(channels, r))

    def axial(p):
        slope = np.maximum(0, 2*np.linalg.norm(p, axis=-1)-1)
        return N+.001*slope*GAIN[0]*(1+.75*p[..., 2])

    for axis, x in axes:
        for n in (6, 7, 8):
            refs = [a for a in rows if (a["radius_nm"], a["wavelength_nm"], a["axis"], a["n"])
                    == (r, w, axis, n) and a["method"] == "direct" and a["transverse"] == x
                    and a["gradient"] == .75]
            if len(refs) != 6:
                raise ValueError("expected six direct windows")

            def field(material):
                out = {}
                voxel(worker, n, axis, x, 3, -21, radius=r, wavelength=w, material=material,
                      fields=out, fields_only=True)
                return out

            direct = field(lambda p: np.where(np.linalg.norm(p, axis=-1) >= .5, polar_index(p), N))
            blank = dict(points=direct["points"], plus=0, minus=0)
            for name, bg in (("raw", blank), ("uniform", field(lambda p: np.full(p.shape[:-1], N))),
                             ("axial", field(axial))):
                delta, omitted = sidebands(direct, bg, w)
                grids = (np.asarray(center)[:, None]+delta).reshape(-1, 4, 4)
                for row in refs:
                    bounds = np.array([phase_bounds(g, row["center_rad"], row["half_width_rad"])
                                       for g in grids])
                    pred = bounds[-1]
                    shift = np.maximum(row["shift"], np.ptp(bounds, axis=0).max(axis=0))
                    resolved = (shift <= SHIFT) & (row["heat_gap_W"] <= SHIFT[2])
                    error = pred-row["ref"]
                    passed = resolved & np.all((abs(error) <= CAP) &
                                               (abs(error) <= .05*np.abs(row["ref"])), axis=0)
                    signs = np.where(pred[0] > SHIFT, 1, np.where(pred[1] < -SHIFT, -1, 0))
                    out = dict(row, method=name, pred=pred.tolist(), residual=error.tolist(),
                               resolved=resolved.tolist(), passed=passed.tolist(), shift=shift.tolist(),
                               pred_sign=np.where(resolved, signs, 0).tolist(), omitted_peak_W=omitted)
                    out["direct_grid_change"] = out.pop("grid_change")
                    yield out


if __name__ == "__main__":
    rows = list(map(json.loads, sys.stdin))
    with session() as worker:
        for r, w in ((142.08, 532), (169, 497)):
            for row in trial(worker, r, w, rows):
                print(json.dumps(row, allow_nan=False), flush=True)
