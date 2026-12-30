"""Synthetic field substitutions in the Green recursion. #1110 comment 8228645272."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.winding_fit import reconstruct
from os_photonics.winding_green import solve
from third_mode import grids, MU, R, COARSE, FINE, STEPS, BASE, continuum, voxel, measure, norm


def inputs(worker):
    sources = list(grids(worker))
    points = np.vstack([p@frame.T for _, _, frame, _, _, _, p, _ in sources])
    for sign in (-1, 1):
        solutions = [continuum(sign, points, *args) for args in
                     [(COARSE, (8, 10, 17), 10), (FINE, (10, 12, 21), 12)]]
        offset = 0
        for setup in sources:
            axis, n, *_, vol = setup
            sl = slice(offset, offset+len(vol))
            offset += len(vol)
            fields, base = voxel(worker, setup, solutions[-1][2][sl], 1+3*sign)
            samples = [[v[sl] for v in sol[3:]] for sol in solutions]
            yield axis, n, sign, points[sl], vol, fields, samples, base, [sol[0] for sol in solutions]


@lru_cache(None)
def settings(sign, i):
    def delta(r, u):
        return (2*r-1)*r*np.sqrt(1-u*u)*np.exp(-1j*sign*np.deg2rad(17))

    grid = (COARSE, FINE)[i]
    args = dict(**BASE, winding=sign, order=grid["order"], radial=(16, 24)[i],
                polar=grid["polar"], degrees=3, delta_index=lambda r, u: .006*delta(r, u),
                cosines=MU)
    return args, solve(**args)


def experiment(axis, n, sign, points, vol, fields, samples, baseline, refs):
    for kind in ("sampled", "voxel"):
        predictions = []
        for i in (0, 1):
            args, clean = settings(sign, i)
            fixed = {}
            for k, f in enumerate(samples[i] if kind == "sampled" else fields, 1):
                values = reconstruct(points_nm=points, volume_nm3=vol, field=f,
                                     targets_nm=clean["points_nm"].reshape(-1, 3),
                                     radius_nm=R, mode=1+k*sign, degree=4)
                fixed[k] = values["field"].reshape(clean["points_nm"].shape)*.006**k
            out = {"green": clean["far_nm"][-1]}
            for key, indices in (("both", [1, 2]), ("first", [1]), ("second", [2])):
                prescribed = {k: fixed[k] for k in indices}
                out[key] = solve(**args, prescribed=prescribed)["far_nm"][-1]
            predictions.append(out)
        for d in STEPS:
            low, ref = [r[d] for r in refs]
            shift = norm(low-ref)/norm(ref)
            rows = {k: measure(v, ref, shift) for k, v in baseline[d].items()}
            for key, f in predictions[-1].items():
                scale = (d/.006)**3
                diff = norm(f-predictions[0][key])*scale/norm(ref)
                rows[key] = measure(f*scale, ref, max(shift, diff))
            yield dict(axis=axis, n=n, sign=sign, kind=kind, d=d, rows=rows)


if __name__ == "__main__":
    with session() as worker:
        for data in inputs(worker):
            for row in experiment(*data):
                print(json.dumps(row, allow_nan=False), flush=True)
