"""Full force/torque audit, #1110 comment 8224928657."""
import numpy as np
from os_photonics.vector_shell import solve, surface_stress
from vector_shell import BASE, COARSE, FINE, R, material, run

CAP = np.repeat([1e-28, 1e-33], 3)


def pair(out):
    return np.r_[out["force_N"], out["torque_vector_Nm"]]


def check(d, j):
    a, b = run(d, j, COARSE), run(d, j)
    angle = np.deg2rad(37)
    c, s = np.cos(angle), np.sin(angle)
    rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    held = solve(**BASE, **FINE, irradiance_W_m2=1000,
                 shell_index=lambda p: material(p@rotation, d, j))
    target = pair(b)
    errors = [pair(a)-target, pair(held)-(target.reshape(2, 3)@rotation.T).ravel()]
    for factor in (1.4, 2.2):
        for out in (b, held):
            stress = surface_stress(radiation=out["radiation"], surface_nm=R*factor,
                                    polar=24, azimuth=49)
            errors.append(pair(stress)-pair(out))
    if j == 3:
        errors.append(target*[1, 1, 0, 1, 1, 0])
    peak = np.max(abs(np.array(errors)), axis=0)
    signs = np.where((peak <= CAP) & (abs(target) > CAP), np.sign(target), 0)
    print(j, d, "N and Nm", target, "peak", peak, "pass", peak <= CAP, "signs", signs)


if __name__ == "__main__":
    for j in (1, 3):
        for d in (-.003, .003):
            check(d, j)
