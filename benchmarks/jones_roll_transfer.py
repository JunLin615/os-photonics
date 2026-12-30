"""Frozen angular weights on a new fourfold sphere. #1110 comment 8238317912."""
import json
import numpy as np
from jones_fourfold_hybrid import background, voxel
from jones_weight_check import (check_weights, VIEWS, rotated, session, projected, BASE, material, central,
                                reference, roll_floor, phase_bounds, SHIFT, CAP)

NEW = dict(BASE, radius_nm=167, wavelength_nm=491)


def fresh(worker):
    data, raw = [], []
    for axis, x, period in VIEWS:
        def fields(run, n, z, v):
            pair = []
            for profile in (material, background):
                out = {}
                direct = voxel(run, n, z, v, 4, -21, radius=NEW["radius_nm"],
                               wavelength=NEW["wavelength_nm"], material=profile, fields=out,
                               fields_only=profile is background or len(raw) > len(data))
                if direct is not None:
                    raw.append(direct[0])
                pair.append(out)
            return pair

        data.append([rotated(worker, axis, x, period*j/16, field_fn=fields)
                     for j in range(16)])
    return data, raw


def freeze(old):
    weights = {}
    for spread in (1., None):
        result = roll_floor(old[-1][:, 3], np.pi, .4, spread=spread, pieces=64, iterations=48)
        weights["free" if spread is None else "bounded"] = np.array(result["weights"])
    for name, w in (("axial", 1.), ("oblique", 0.), ("mixed", .2)):
        weights[name] = np.repeat([w, 1-w], 16)/16
    return weights


def uncorrected(raw, refs, gap):
    from itertools import product
    for axis, samples in zip(("axial", "oblique"), raw):
        for phi, width in product((np.pi/2, 0, np.pi, -np.pi/2, np.pi/4), (.04, .4)):
            coarse, ref = [phase_bounds(row, phi, width) for row in refs]
            first, pred = [phase_bounds(row, phi, width) for row in samples]
            shift = np.maximum(abs(first-pred), abs(ref-coarse)).max(axis=0)
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)

            def sign(a):
                return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

            yield dict(method="direct_"+axis, stages=["quadrature"], keys=["Fz_N", "Tz_Nm",
                       "net_W", "other_W"], center_rad=phi, half_width_rad=width,
                       held=phi in (-np.pi/2, np.pi/4), ref=ref.tolist(), pred=pred.tolist(),
                       residual=error.tolist(), shifts=[shift.tolist()], heat_gap_W=float(gap),
                       resolved=[resolved.tolist()], passed=[passed.tolist()],
                       ref_sign=sign(ref).tolist(), pred_sign=[np.where(resolved, sign(pred), 0).tolist()])


def trial(weights, grids, raw, matrix, centers, refs, gap):
    if len(raw) != 2:
        raise ValueError("need both direct controls")
    yield from uncorrected(raw, refs, gap)
    for name, w in weights.items():
        yield from check_weights(grids, np.array(matrix), centers, refs, gap, w,
                                 NEW["wavelength_nm"], method=name)


if __name__ == "__main__":
    with session() as worker:
        old = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
               for axis, x, period in VIEWS]
        weights = freeze(projected(old))
        data, raw = fresh(worker)
    for row in trial(weights, data, raw, projected(data, NEW["wavelength_nm"]),
                     central(NEW), *reference(NEW, material, start=1)):
        print(json.dumps(row, allow_nan=False), flush=True)
