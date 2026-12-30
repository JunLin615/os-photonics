"""Shared and released quadrature coefficients. #1110 comment 8233490220."""
import json
from itertools import product
import numpy as np
from os_photonics.jones_steps import solve, _channel
from os_photonics.jones_common import _search
from voxel_jones import PHASE, SHIFT, continuum
from jones_reflection import CASES


def released(channels, depth):
    charts = {s: [g for row in channels for item in row["observations"]
                  for g in _channel(dict(row, observations=[item]), s)] for s in (1, -1)}
    return _search(charts, "synthetic separate calibration", depth, 4096)


def trial(j, angle):
    held = [.37, 1.61]
    phases = [*PHASE, *held, *(p+np.pi/2 for p in held)]
    (low, data), gap = continuum(j, angle, phases=phases)
    shift = abs(low-data).max(axis=0)
    if not np.all(shift <= SHIFT) or gap > SHIFT[2]:
        raise ArithmeticError("unresolved shell reference")
    for scale, depth, i, swap in product((1, 10), (16, 32), (0, 1), (0, 1, 2)):
        rows = []
        for k, name in enumerate(("axial_N", "torque_Nm", "net_W", "other_W")):
            e = float(scale*SHIFT[k])
            observations = []
            for turn in (0, 1):
                at = 1-i if swap > turn and k == 1 else i
                observations.append([turn, float(data[4+2*turn+at, k]), e])
            rows.append(dict(quantity=name, values=data[:4, k].tolist(), errors=[e]*4,
                             observations=observations))
        yield dict(j=j, angle_deg=angle, scale=scale, depth=depth, first_rad=held[i], swap=swap,
                   shift=shift.tolist(), gap_W=gap, channels=rows, released=released(rows, depth),
                   shared=solve(source="synthetic paired transfer", channels=rows, depth=depth))


if __name__ == "__main__":
    for j, angle in CASES:
        for row in trial(j, angle):
            print(json.dumps(row, allow_nan=False), flush=True)
