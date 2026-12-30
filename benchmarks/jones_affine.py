"""Broken z-reflection holdout. #1110 comment 8233717619."""
from itertools import product
import json
import numpy as np
from os_photonics.jones_affine import solve
from os_photonics.jones_steps import solve as mirror
from os_photonics.vector_shell import solve as shell
from voxel_jones import R, N, LIGHT, SHIFT, PHASE, profile


def reference(gamma):
    def material(p):
        return N+(profile(p, 3, -21)-N)*(1+gamma*p[..., 2])

    held = [.37, 1.61]
    grids, gap = [], []
    for i, order in enumerate((13, 15)):
        grids.append([])
        for phi in [*PHASE, *held, *(p+np.pi/2 for p in held)]:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
            out = shell(**LIGHT, radius_nm=R, core=N, waves=waves, shell_index=material,
                        order=order, radial=14+2*i, polar=22+4*i, azimuth=45+8*i)
            grids[-1].append([out["axial_N"], out["torque_Nm"], out["net_W"],
                              out["power_W"][abs(out["m"]) != 1].sum()])
            gap.append(abs(out["heat_W"]-out["net_W"]))
    return np.array(grids), max(gap)


def trial(gamma):
    (low, data), gap = reference(gamma)
    shift = abs(low-data).max(axis=0)
    if not np.all(shift <= SHIFT) or gap > SHIFT[2]:
        raise ArithmeticError("unresolved shell reference")
    for scale, i, swap in product((1, 10), (0, 1), (False, True)):
        rows = []
        for k, name in enumerate(("axial_N", "torque_Nm", "net_W", "other_W")):
            e = float(scale*SHIFT[k])
            at = 1-i if swap and k == 1 else i
            rows.append(dict(quantity=name, values=data[:4, k].tolist(), errors=[e]*4,
                             observations=[[0, float(data[4+at, k]), e],
                                           [1, float(data[6+at, k]), e]]))
        args = dict(source="synthetic axial contrast", channels=rows, depth=32)
        yield dict(gamma=gamma, scale=scale, first_rad=[.37, 1.61][i], swap=swap,
                   shift=shift.tolist(), gap_W=gap, channels=rows,
                   affine=solve(**args), mirror=mirror(**args))


if __name__ == "__main__":
    for gamma in (0, .3, -.6):
        for row in trial(gamma):
            print(json.dumps(row, allow_nan=False), flush=True)
