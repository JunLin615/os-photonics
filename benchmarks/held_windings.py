"""Transfer the fixed degree-four hybrid to new grids and wavelengths. #1110 8228730869."""
import json
from functools import lru_cache
import numpy as np
from os_photonics import session
from os_photonics.vector_shell import solve as boundary
from os_photonics.winding_green import solve
from os_photonics.winding_fit import reconstruct
from third_mode import MU, R, N, COARSE, FINE, STEPS, BASE, voxel, measure, norm, pair
from graded_spatial import prepare


def step(p, j):
    z = p[..., 0]+1j*np.sign(j)*p[..., 1]
    return np.maximum(0, 2*np.linalg.norm(p, axis=-1)-1)*z**abs(j)*np.exp(-1j*j*np.deg2rad(17))


@lru_cache(None)
def references(wave, j, i):
    def delta(r, u):
        return .006*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)*np.exp(-1j*j*np.deg2rad(17))

    base = dict(BASE, wavelength_nm=wave)
    grid = (COARSE, FINE)[i]
    args = dict(**base, winding=j, order=grid["order"], radial=(16, 24)[i],
                polar=grid["polar"], degrees=3, delta_index=delta, cosines=MU)
    refs = {}
    for d in STEPS:
        out = boundary(**base, **dict(grid, polar=len(MU)), irradiance_W_m2=1000,
                       shell_index=lambda p: N+d*step(p, j))
        refs[d] = np.fft.fft(out["far_nm"], axis=1)[:, 1+3*j]/grid["azimuth"]
    return refs, args, solve(**args)


def experiment(worker, setup, wave, j):
    axis, n, frame, *_, p, vol = setup
    points = p@frame.T
    fields, base = voxel(worker, setup, step(points/R, j), 1+3*j, wave)
    refs, estimates = [], []
    for i in (0, 1):
        ref, args, green = references(wave, j, i)
        refs.append(ref)
        out = dict(green=green["far_nm"][-1])
        fixed = {}
        for k, f in enumerate(fields, 1):
            q = green["points_nm"]
            try:
                fit = reconstruct(points_nm=points, volume_nm3=vol, field=f, targets_nm=q.reshape(-1, 3),
                                  radius_nm=R, mode=1+k*j, degree=4)
            except ArithmeticError:
                continue
            fixed[k] = fit["field"].reshape(q.shape)*.006**k
        for key, indices in (("both", [1, 2]), ("first", [1]), ("second", [2])):
            if all(k in fixed for k in indices):
                out[key] = solve(**args, prescribed={k: fixed[k] for k in indices})["far_nm"][-1]
        estimates.append(out)
    for d in STEPS:
        low, ref = [r[d] for r in refs]
        powers = [2*np.pi*1e-15*norm(v)**2 for v in (low, ref)]
        shift = norm(low-ref)/norm(ref) if norm(ref) else None
        result = dict(wave=wave, axis=axis, n=n, winding=j, d=d, ref_nm=pair(ref),
                      powers_W=powers, shift=shift)
        if min(powers) <= 1e-36 or shift > .005:
            yield dict(result, status="weak" if min(powers) <= 1e-36 else "unstable")
            continue
        rows = {k: measure(v, ref, shift) for k, v in base[d].items()}
        for key, f in estimates[-1].items():
            if key in estimates[0]:
                scale = (d/.006)**3
                diff = norm(f-estimates[0][key])*scale/norm(ref)
                rows[key] = measure(f*scale, ref, max(shift, diff))
        yield dict(result, status="resolved" if len(rows) == 8 else "partial", rows=rows)


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([1, 2, 3], [2, -1, 0]), ([3, -1, 4], [1, 3, 0])]:
            for n in (6, 8):
                frame, _, _, sphere, run, sites, p, _, _, vol = prepare(worker, n, 0, axis, transverse)
                setup = axis, n, frame, sphere, run, sites, p, vol
                for wave in (532, 488):
                    for j in (-1, 1, -2, 2):
                        for row in experiment(worker, setup, wave, j):
                            print(json.dumps(row, allow_nan=False), flush=True)
