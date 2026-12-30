"""Signed winding with z reflection. #1110 comment 8233181634."""
from itertools import product
import json
import numpy as np
from os_photonics import session
from os_photonics.green_jones import mirror_quadratures
from voxel_jones import AXES, SHIFT, continuum, voxel, score
from winding_selection import STUDY, reference, project

CASES = [*STUDY, (-3, 27)]
PARITY = [-1, 1, 1, 1]


def check(j, angle):
    a, gap = continuum(j, angle, phases=[.37, np.pi-.37])
    shift = np.maximum(abs(a[0]-a[1]).max(axis=0),
                       abs(a[:, 0]*PARITY-a[:, 1]).max(axis=0))
    return shift, gap


def trial(run, refs, gaps, mirrors, axis, x):
    previous = {}
    for n in (6, 7, 8):
        bg = {}
        voxel(run, n, axis, x, 0, 0, fields=bg)
        for j, angle in CASES:
            if n == 8 and j != 3:
                continue
            data = {}
            voxel(run, n, axis, x, j, angle, fields=data)
            target, gap = refs[j]
            shift, closure = mirrors[j]
            delta, omitted = project(data, bg, j, False)
            raw = refs[0][0]+delta
            symmetric = [mirror_quadratures(t, PARITY) for t in raw]
            for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                for name, values in (("allowed", raw), ("mirror", symmetric)):
                    row = score(previous, n, axis, x, j, angle, center, width, name,
                                values, target, gap, refs[0][1], None)
                    if max(gaps[j]) > SHIFT[3] or (name == "mirror" and
                            (closure > SHIFT[2] or not np.all(shift <= SHIFT))):
                        row.update(resolved=[False]*4, passed=[False]*4, pred_sign=[0]*4)
                    yield dict(**row, reference_m1_change_W=gaps[j][0],
                               reference_forbidden_W=gaps[j][1],
                               discarded_sample_peak_W=omitted, mirror_shift=shift.tolist(),
                               mirror_heat_gap_W=closure)


if __name__ == "__main__":
    refs, gaps = reference(CASES)
    mirrors = {j: check(j, angle) for j, angle in CASES}
    with session() as worker:
        for pair in AXES:
            for row in trial(worker, refs, gaps, mirrors, *pair):
                print(json.dumps(row, allow_nan=False), flush=True)
