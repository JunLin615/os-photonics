"""Paired winding increments for coherent grid mixtures. #1110 comment 8238182742."""
import json
import numpy as np
from os_photonics.sideband_forms import forms
from jones_fourfold_grid import session, rotated, VIEWS, average, W, SHIFT
from jones_cubic import mix


def projected(grids, wavelength=W):
    return [forms(sources=sum(grids, []), direction=[0, 0, 1], wavelength_nm=wavelength, winding=4,
                  irradiance_W_m2=1000, nodes=n, cutoff=n) for n in (12, 20)]


def raw(grids):
    for count in (1, 4, 8, 16):
        pair = [g[::16//count] for g in grids]
        for w in (1., 0., .2, .5) if count == 16 else (1., 0., .2):
            data = pair[0] if w == 1 else pair[1] if w == 0 else mix(pair, (w, 1-w))
            yield count, w, average(data)[0]


def trial(values, cases):
    for count, w, direct in cases:
        weights = np.zeros((2, 16))
        weights[:, ::16//count] = np.array([w, 1-w])[:, None]/count
        estimates = weights.ravel()@np.array(values)@weights.ravel()
        error = abs(estimates-direct).max(axis=(0, 1))
        yield dict(count=count, z_weight=w, keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                   direct=direct.tolist(), forms=estimates.tolist(), max_error=error.tolist(),
                   passed=(error < 1e-6*SHIFT).tolist())


if __name__ == "__main__":
    with session() as worker:
        grids = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
                 for axis, x, period in VIEWS]
    for item in trial(projected(grids), raw(grids)):
        print(json.dumps(item, allow_nan=False), flush=True)
