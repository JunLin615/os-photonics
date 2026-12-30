"""Independent fourfold shell holdout. #1110 comment 8236373751."""
import json
from itertools import product
import numpy as np
from jones_odd_voxel import reference, session, voxel, N
from jones_paired_voxel import ROT, phase_bounds, SHIFT, CAP

AXES = [([0, 0, 1], [1, 0, 0]), ([2, 3, 6], [3, -2, 0])]
WEIGHTS = {-8: .4j, -4: -.2+.3j, 0: -.25+.25j, 4: 1, 8: .6}
G = -.625
R, W = 176, 461


def material(p):
    r = np.linalg.norm(p, axis=-1)
    u = ROT*(p[..., 0]+1j*p[..., 1])
    change = sum(
        g*(u if j >= 0 else u.conj())**abs(j) for j, g in WEIGHTS.items())
    return N+.001*np.maximum(0, 2*r-1)*(1+G*p[..., 2])*change


def trial(worker):
    base = dict(radius_nm=R, wavelength_nm=W, core=N, irradiance_W_m2=1000)
    refs, gap = reference(base, material, start=1)
    for axis, x in AXES:
        previous = {}
        for n in (6, 7, 8):
            args = dict(radius=R, wavelength=W)
            direct, _ = voxel(worker, n, axis, x, 4, -21, **args, material=material)
            for phi, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                coarse, ref = [phase_bounds(a, phi, width) for a in refs]
                windows = np.array([phase_bounds(a, phi, width) for a in direct])
                pred = windows[-1]
                shift = np.maximum(abs(coarse-ref), np.ptp(windows, axis=0)).max(axis=0)
                resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
                residual = pred-ref
                passed = resolved & np.all((abs(residual) <= CAP) &
                                           (abs(residual) <= .05*abs(ref)), axis=0)
                key = phi, width
                change = abs(pred-previous[key]).max(axis=0).tolist() if key in previous else None
                previous[key] = pred
                def sign(row):
                    return np.where(row[0] > SHIFT, 1, np.where(row[1] < -SHIFT, -1, 0))
                yield dict(radius_nm=R, wavelength_nm=W, axis=axis, transverse=x, n=n,
                           gradient=G, center_rad=phi, half_width_rad=width, method="direct",
                           keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=gap,
                           pred=pred.tolist(), ref=ref.tolist(),
                           ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                           residual=residual.tolist(), passed=passed.tolist(), shift=shift.tolist(),
                           grid_change=change, resolved=resolved.tolist())


if __name__ == "__main__":
    with session() as worker:
        for item in trial(worker):
            print(json.dumps(item, allow_nan=False), flush=True)
