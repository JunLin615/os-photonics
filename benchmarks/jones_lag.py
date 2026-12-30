"""Shared shift after a quarter turn. #1110 comment 8233568323."""
from itertools import product
import json
import numpy as np
from os_photonics.jones_steps import solve
from voxel_jones import PHASE, SHIFT, continuum
from jones_reflection import CASES


def trial(j, angle):
    held = [.37, 1.61]
    lags = [1/128, -1/137]
    phases = [*PHASE, *held, *(p+np.pi/2+2*np.arctan(t) for t in lags for p in held)]
    (low, data), gap = continuum(j, angle, phases=phases)
    shift = abs(low-data).max(axis=0)
    if not np.all(shift <= SHIFT) or gap > SHIFT[2]:
        raise ArithmeticError("unresolved shell reference")
    for scale, h, i, swap in product((1, 10), (0, 1), (0, 1), (False, True)):
        rows = []
        for k, name in enumerate(("axial_N", "torque_Nm", "net_W", "other_W")):
            e = float(scale*SHIFT[k])
            at = 1-i if swap and k == 1 else i
            rows.append(dict(quantity=name, values=data[:4, k].tolist(), errors=[e]*4,
                             observations=[[0, float(data[4+at, k]), e],
                                           [1, float(data[6+2*h+at, k]), e]]))
        args = dict(source="synthetic delayed exposure", channels=rows, depth=32)
        yield dict(j=j, angle_deg=angle, scale=scale, first_rad=held[i], swap=swap,
                   shift=shift.tolist(), gap_W=gap, channels=rows, tangent=lags[h],
                   exact_step=solve(**args), common_lag=solve(**args, step_tangent_radius=1/64))


if __name__ == "__main__":
    for j, angle in CASES:
        for row in trial(j, angle):
            print(json.dumps(row, allow_nan=False), flush=True)
