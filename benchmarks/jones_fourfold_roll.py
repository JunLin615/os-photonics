"""Angular sampling of the worst continuous-field grid. #1110 comment 8237045856."""
from itertools import product
import json
import numpy as np
from jones_fourfold_current import (session, voxel, material, background, BASE, continuum,
                                    central, projected, sidebands, phase_bounds, SHIFT, CAP)

AXIS, X = [0, 0, 1], [1, 0, 0]


def rotations(worker):
    # Only the original sphere sites and volumes are needed from the voxel model.
    grid = {}
    voxel(worker, 6, AXIS, X, 4, -21, radius=BASE["radius_nm"],
          wavelength=BASE["wavelength_nm"], material=material, fields=grid, fields_only=True)
    data = []
    for j in range(8):
        c, s = np.cos(j*np.pi/16), np.sin(j*np.pi/16)
        points = grid["points"]@np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        pair = [dict(points=points, volume=grid["volume"], direction=grid["direction"],
                     index=fn(points/BASE["radius_nm"])) for fn in (material, background)]
        data.append((AXIS, X, 6, np.eye(3), pair))
    return data


def angular(data, fields, indices):
    """Average complex sources by assigning each rotated grid equal volume."""
    size = len(data[0][-1][0]["points"])
    rows = []
    for grid in fields:
        pair = []
        for i in (0, 1):
            pieces = []
            for j in indices:
                a = data[j][-1][i]
                pieces.append(projected(a, a["volume"]/len(indices), grid[i, :, j*size:(j+1)*size]))
            combined = {k: np.concatenate([p[k] for p in pieces]) for k in ("points", "plus", "minus")}
            pair.append(dict(combined, direction=AXIS))
        rows.extend(sidebands(*pair, BASE["wavelength_nm"], winding=4)[0])
    return np.array(rows)


def trial(data, centers, refs, gap, fields):
    groups = [[j] for j in range(8)]+[list(range(0, 8, 2)), list(range(8))]
    samples = [(centers[:, None]+angular(data, fields, group)).reshape(-1, 4, 4)
               for group in groups]
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        low, ref = [phase_bounds(row, center, width) for row in refs]
        bounds = np.array([[phase_bounds(row, center, width) for row in case] for case in samples])
        for indices, windows in zip(groups, bounds):
            pred = windows[-1]
            # Only the finest angular estimate also tests the change from four rotations.
            compared = np.vstack(bounds[-2:]) if len(indices) == 8 else windows
            shift = np.maximum(abs(low-ref), np.ptp(compared, axis=0)).max(axis=0)
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) & (abs(error) <= .05*abs(ref)), axis=0)

            def sign(v):
                return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

            yield dict(radius_nm=BASE["radius_nm"], wavelength_nm=BASE["wavelength_nm"],
                       axis=AXIS, n=6, rotations_pi_16=indices, center_rad=center, half_width_rad=width,
                       keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], heat_gap_W=float(gap),
                       ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                       difference_from_eight=(pred-bounds[-1, -1]).tolist(),
                       shift=shift.tolist(), resolved=resolved.tolist(), passed=passed.tolist(),
                       ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist())


if __name__ == "__main__":
    with session() as worker:
        data = rotations(worker)
    for row in trial(data, central(), *continuum(BASE, data)):
        print(json.dumps(row, allow_nan=False), flush=True)
