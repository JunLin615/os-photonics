"""Odd-winding and beam-rotation diagnostics. #1110 comment 8232992426."""
import json
from itertools import product

import numpy as np
from os_photonics import session
from voxel_jones import CASES, AXES, continuum, voxel, score


def trial(run, refs, axis, x):
    previous = {}
    for n in (6, 7):
        backgrounds = [voxel(run, n, axis, x, 0, 0, quarter_turn=q)[0] for q in (False, True)]
        for j, angle in CASES[1::2]:
            target, gap = refs[j]

            checks = []

            def matched(q, flip):
                raw, stress = voxel(run, n, axis, x, j, angle+180*flip/j, quarter_turn=q)
                if stress is not None:
                    checks.append(stress)
                return raw-backgrounds[q]+refs[0][0]

            a, b = matched(False, False), matched(False, True)
            methods = dict(matched=a, even=(a+b)/2)
            if j == 3:
                c, d = matched(True, False), matched(True, True)
                methods.update(rotated=(a+c)/2, both=(a+b+c+d)/4)
            stress = np.max(checks, axis=0).tolist() if checks else None
            for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
                for name, data in methods.items():
                    yield score(previous, n, axis, x, j, angle, center, width, name,
                                data, target, gap, refs[0][1], stress)


if __name__ == "__main__":
    refs = {j: continuum(j, angle) for j, angle in CASES if j != 2}
    with session() as worker:
        for pair in AXES:
            for row in trial(worker, refs, *pair):
                print(json.dumps(row, allow_nan=False), flush=True)
