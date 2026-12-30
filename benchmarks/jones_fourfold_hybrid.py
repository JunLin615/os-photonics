"""Central Green channels plus noncentral voxel differences. #1110 comment 8236673723."""
from itertools import product
import json
import numpy as np
from os_photonics import session
from os_photonics.green_jones import axial_flux, illuminate
from jones_fourfold import AXES, voxel
from jones_paired_voxel import center_rows, sidebands
from jones_sectoral import (BASE, PHASE, WEIGHTS, R, W, G, N, CAP, SHIFT,
                            material, models, phase_bounds, reference)


def background(p):
    r = np.linalg.norm(p, axis=-1)
    return N+.001*np.maximum(0, 2*r-1)*(1+G*p[..., 2])*WEIGHTS[0]


def fields(worker, n, axis, x):
    data, bg = {}, {}
    for out, profile in ((data, material), (bg, background)):
        voxel(worker, n, axis, x, 4, -21, radius=R, wavelength=W, material=profile,
              fields=out, fields_only=True)
    return data, bg


def central(base=BASE):
    rows = []
    for channels in models(base):
        # center_rows also masks noncentral channels in place.
        stress = center_rows(channels, base["radius_nm"])
        flux = []
        for phi in PHASE:
            a = illuminate(channels=channels, degree=2, forward=[1, 0],
                           reverse=[0, np.exp(1j*phi)])
            row = axial_flux(radiation=a["radiation"])
            flux.append([row[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")])
        rows.extend([flux, *stress])
    return np.array(rows)


def trial(worker, refs, gap):
    centers = central()
    for axis, x in AXES:
        previous = {}
        for n in (6, 7, 8):
            delta, ignored = sidebands(*fields(worker, n, axis, x), W, winding=4)
            combined = (centers[:, None]+delta).reshape(-1, 4, 4)
            for phi, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                coarse, ref = [phase_bounds(a, phi, width) for a in refs]
                windows = np.array([phase_bounds(a, phi, width) for a in combined])
                pred = windows[-1]
                shift = np.maximum(abs(coarse-ref), np.ptp(windows, axis=0)).max(axis=0)
                resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
                error = pred-ref
                passed = resolved & np.all((abs(error) <= CAP) &
                                           (abs(error) <= .05*abs(ref)), axis=0)
                key = phi, width
                change = abs(pred-previous[key]).max(axis=0).tolist() if key in previous else None
                previous[key] = pred

                def sign(v):
                    return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

                yield dict(radius_nm=R, wavelength_nm=W, axis=axis, transverse=x, n=n,
                           center_rad=phi, half_width_rad=width, method="hybrid",
                           keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=gap,
                           pred=pred.tolist(), ref=ref.tolist(), residual=error.tolist(),
                           ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                           grid_change=change, shift=shift.tolist(), resolved=resolved.tolist(),
                           passed=passed.tolist(), omitted_quadrature_max_W=ignored)


if __name__ == "__main__":
    with session() as worker:
        for item in trial(worker, *reference(BASE, material, start=1)):
            print(json.dumps(item, allow_nan=False), flush=True)
