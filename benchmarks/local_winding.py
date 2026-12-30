"""Remove and restore known radial polarization. #1110 comment 8229611300."""
import json
import numpy as np
from os_photonics import session
from os_photonics.graded_interior import electric
from winding_split import step, trial, prepare, R, N


def local(points, wave, j, order):
    field = electric(points_nm=points, wavelength_nm=wave, radius_nm=R, core=N, edge=N,
                     jones=np.array([1, 1j])/np.sqrt(2), counter=1j, order=order)
    radius = np.linalg.norm(points, axis=1)
    normal = points/np.where(radius > 0, radius, 1)[:, None]
    radial = np.sum(normal*field, axis=1)
    return normal*(-2*.006*step(points/R, j)*radial/N)[:, None]


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([1, 2, 3], [2, -1, 0]), ([3, -1, 4], [1, 3, 0]),
                                 ([1, 3, -2], [3, -1, 0]), ([-2, 1, 4], [1, 2, 0])]:
            held = axis[1] in (3, 1)
            for n in ((7,) if held else (6, 8)):
                frame, _, _, sphere, run, sites, p, _, _, vol = prepare(worker, n, 0, axis, transverse)
                setup = axis, n, frame, sphere, run, sites, p, vol
                for wave in ((515,) if held else (532, 488)):
                    for j in (-2, 2):
                        for row in trial(worker, setup, wave, j, local):
                            print(json.dumps(row, allow_nan=False), flush=True)
