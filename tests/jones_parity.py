"""Odd angular contrast and threefold rotational invariance of axial transfers."""
import numpy as np
from os_photonics.vector_shell import solve


def flux(j, sign, rotation):
    x, y = np.eye(3)[:2]
    if rotation:
        x, y = y, -x
    waves = ([[0, 0, 1], [0, 0, -1]], [x, y*np.exp(.37j)])
    core = 1.5+.01j

    def profile(p):
        d = .003*sign*(2*np.linalg.norm(p, axis=-1)-1)
        return core+d*(p[..., 0]+1j*p[..., 1])**j

    a = solve(waves=waves, irradiance_W_m2=1000, core=core, shell_index=profile,
              radius_nm=142.08, wavelength_nm=532, order=8, radial=10, polar=16, azimuth=33)
    return np.array([a["axial_N"], a["torque_Nm"], a["net_W"],
                     a["power_W"][abs(a["m"]) != 1].sum()])


for j in (1, 3):
    direct = flux(j, 1, False)
    limit = np.array([1e-28, 1e-33, 1e-18, 1e-20])
    assert np.all(abs(direct-flux(j, -1, False)) <= limit)
    same = np.all(abs(direct-flux(j, 1, True)) <= limit)
    assert same == (j == 3)
