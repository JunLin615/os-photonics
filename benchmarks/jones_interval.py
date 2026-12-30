"""Continuous phase interval versus direct synthetic shell samples. #1110 comment 8233294461."""
import json
from itertools import product
import numpy as np
from os_photonics.jones_interval import solve
from os_photonics.green_jones import phase_bounds
from voxel_jones import continuum, SHIFT, CAP
from jones_reflection import CASES

KEYS = ["axial_N", "torque_Nm", "net_W", "other_W"]


def trial(j, angle):
    (low, fine), gap = continuum(j, angle)
    # Two independent field solves off the four nominal phases.
    (_, held), held_gap = continuum(j, angle, phases=[.37, 1.61])
    replay = np.array([phase_bounds(fine, p, 0)[0] for p in (.37, 1.61)])
    sensitivity = np.maximum(abs(low-fine).max(axis=0), abs(replay-held).max(axis=0))
    resolved = (sensitivity <= SHIFT) & (max(gap, held_gap) <= SHIFT[2])
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        phase = np.linspace(center-width, center+width, 1001)
        grid = (fine.mean(axis=0)+np.outer(np.cos(phase), (fine[0]-fine[2])/2)
                +np.outer(np.sin(phase), (fine[1]-fine[3])/2))
        truth = phase_bounds(fine, center, width)
        for scale, mirror in product((1, 10), (False, True)):
            records = []
            for k, name in enumerate(KEYS):
                parity = ("odd" if k == 0 else "even") if mirror else "none"
                row = solve(source="synthetic configuration reference", quantity=name,
                            values=fine[:, k].tolist(), errors=[float(SHIFT[k]*scale)]*4,
                            resolution=float(SHIFT[k]), parity=parity, center_rad=center,
                            half_width_rad=width)
                if row["interval"] is not None:
                    lo, hi = row["interval"]
                    error = abs(np.array([lo, hi])-truth[:, k])
                    row.update(grid_covered=bool(lo <= grid[:, k].min() <= grid[:, k].max() <= hi),
                               covered=bool(lo <= truth[0, k] <= truth[1, k] <= hi),
                               error=error.tolist(),
                               accurate=bool(resolved[k] and np.all((error <= CAP[k]) &
                                             (error <= .05*abs(truth[:, k])))))
                records.append(row)
            yield dict(j=j, angle_deg=angle, scale=scale, mirror=mirror, records=records,
                       sensitivity=sensitivity.tolist(), heat_gap_W=max(gap, held_gap),
                       resolved=resolved.tolist(), truth=truth.tolist())


if __name__ == "__main__":
    for j, angle in CASES:
        for row in trial(j, angle):
            print(json.dumps(row, allow_nan=False), flush=True)
