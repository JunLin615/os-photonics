"""Re-solve rotated voxel grids and average sources. #1110 comment 8237762489."""
from itertools import product
import json
import numpy as np
from jones_fourfold_hybrid import (session, fields, material, BASE, reference, central,
                                   sidebands, phase_bounds, SHIFT, CAP, W)

VIEWS = [([0, 0, 1], [1, 0, 0], np.pi/2), ([2, -1, 3], [1, 2, 0], 2*np.pi)]


def rotated(worker, axis, x, angle, field_fn=fields):
    """Return coordinates and both source differences in a common beam frame."""
    z = axis/np.linalg.norm(axis)
    u = x/np.linalg.norm(x)
    v = u*np.cos(angle)-np.cross(z, u)*np.sin(angle)
    frame = np.stack([v, np.cross(z, v), z])
    full, bg = field_fn(worker, 6, z, v)
    np.testing.assert_array_equal(full["points"], bg["points"])
    return (full["points"]@frame.T, (full["plus"]-bg["plus"])@frame.T,
            (full["minus"]-bg["minus"])@frame.T)


def average(sources, wavelength=W):
    points, plus, minus = map(np.vstack, zip(*sources))
    data = dict(points=points, direction=[0, 0, 1],
                plus=plus/len(sources), minus=minus/len(sources))
    zero = np.zeros_like(plus)
    return sidebands(data, dict(data, plus=zero, minus=zero), wavelength, winding=4)


def trial(worker, centers, refs, gap):
    for axis, x, period in VIEWS:
        sources = [rotated(worker, axis, x, period*j/16) for j in range(16)]
        yield from score(centers, refs, gap, sources, axis=axis, transverse=x, period_rad=period)


def score(centers, refs, gap, sources, **geometry):
    previous = {}
    for count in (1, 4, 8, 16):
        delta, ignored = average(sources[::16//count])
        samples = (centers[:, None]+delta).reshape(-1, 4, 4)
        for key in product((np.pi/2, 0, np.pi), (.04, .4)):
            low, ref = [phase_bounds(row, *key) for row in refs]
            windows = np.array([phase_bounds(row, *key) for row in samples])
            pred = windows[-1]
            compared = np.vstack([previous[key], windows]) if count >= 8 else windows
            shift = np.maximum(abs(low-ref), np.ptp(compared, axis=0)).max(axis=0)
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) &
                                       (abs(error) <= .05*abs(ref)), axis=0)
            change = (pred-previous[key][-1]).tolist() if key in previous else None
            previous[key] = windows

            def sign(a):
                return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

            yield dict(radius_nm=BASE["radius_nm"], wavelength_nm=W, n=6, **geometry,
                       count=count, center_rad=key[0],
                       half_width_rad=key[1], keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                       heat_gap_W=float(gap), omitted_quadrature_max_W=ignored,
                       pred=pred.tolist(), ref=ref.tolist(), residual=error.tolist(),
                       change=change, shift=shift.tolist(), resolved=resolved.tolist(),
                       passed=passed.tolist(), ref_sign=sign(ref).tolist(),
                       pred_sign=np.where(resolved, sign(pred), 0).tolist())


if __name__ == "__main__":
    with session() as worker:
        for row in trial(worker, central(), *reference(BASE, material, start=1)):
            print(json.dumps(row, allow_nan=False), flush=True)
