"""Broken equatorial symmetry on Cartesian sites. #1110 comment 8235607258."""
import json
from itertools import product
import numpy as np
from os_photonics import session
from os_photonics.vector_shell import solve
from jones_multipath import PHASE, values, N, index
from jones_odd import polar_index
from voxel_jones import AXES, voxel, score


def reference(base, material, *, start=0):
    rows, gaps = [], []
    for i in (start, start+1):
        rows.append([])
        for phi in PHASE:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
            out = solve(**base, shell_index=material, waves=waves, order=13+2*i,
                        radial=14+2*i, polar=22+4*i, azimuth=45+8*i)
            rows[-1].append(values(out))
            gaps.append(abs(out["heat_W"]-out["net_W"]))
    return np.array(rows), max(gaps)


def trial(worker, r, w):
    base = dict(radius_nm=r, wavelength_nm=w, core=N, irradiance_W_m2=1000)
    profiles = dict(direct=polar_index, even=index, uniform=lambda p: np.full(p.shape[:-1], N))
    refs = {name: reference(base, material) for name, material in profiles.items()}
    target, gap = refs["direct"]
    for axis, x in AXES:
        previous = {}
        for n in (6, 7, 8):
            for name, material in profiles.items():
                def sites(p):
                    # The perturbation starts at half the outer radius.
                    return np.where(np.linalg.norm(p, axis=-1) >= .5, material(p), N)

                raw, _ = voxel(worker, n, axis, x, 3, -21, radius=r, wavelength=w, material=sites)
                if name == "direct":
                    direct = raw
                    data = direct
                else:
                    data = direct-raw+refs[name][0]
                for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                    row = score(previous, n, axis, x, 3, -21, center, width, name, data,
                                target, gap, refs[name][1], None)
                    del row["j"]
                    yield dict(row, radius_nm=r, wavelength_nm=w, windings=[-6, -3, 0, 3, 6],
                               gradient=.75, heat_gap_W=max(gap, refs[name][1]))


if __name__ == "__main__":
    with session() as worker:
        for geometry in ((142.08, 532), (169, 497)):
            for result in trial(worker, *geometry):
                print(json.dumps(result, allow_nan=False), flush=True)
