"""Shared phase with a reversed torque reading control. #1110 comment 8233409475."""
import json
from itertools import product
from os_photonics.jones_common import solve
from voxel_jones import SHIFT, continuum
from jones_reflection import CASES


def trial(j, angle):
    (_, data), gap = continuum(j, angle, phases=[0., 1.5707963267948966, 3.141592653589793,
                                                4.71238898038469, .37, 1.61])
    for scale, mirror, depth, held, swap in product((1, 10), (False, True), (16, 32), (0, 1),
                                                   (False, True)):
        rows = []
        for k, name in enumerate(("axial_N", "torque_Nm", "net_W", "other_W")):
            parity = ("odd" if k == 0 else "even") if mirror else "none"
            at = 1-held if swap and k == 1 else held
            e = float(scale*SHIFT[k])
            rows.append(dict(quantity=name, values=data[:4, k].tolist(), errors=[e]*4,
                             parity=parity, reading=float(data[4+at, k]), error=e))

        def check(channels):
            return solve(source="synthetic angular shell", channels=channels, depth=depth)

        yield dict(j=j, angle_deg=angle, scale=scale, mirror=mirror, depth=depth, held=held,
                   swap=swap, gap_W=gap, channels=rows, joint=check(rows),
                   individual=[check([r]) for r in rows])


if __name__ == "__main__":
    for j, angle in CASES:
        for row in trial(j, angle):
            print(json.dumps(row, allow_nan=False), flush=True)
