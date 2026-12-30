"""Quadrature projection and a non-threefold negative control."""
import numpy as np
from os_photonics.green_jones import mirror_quadratures
from os_photonics.vector_shell import solve

a = np.array([[1, 1], [2, 2], [3, 3], [4, 4]])
projected = mirror_quadratures(a, [-1, 1])
np.testing.assert_array_equal(projected, [[-1, 2], [0, 2], [1, 2], [0, 4]])
np.testing.assert_array_equal(projected, mirror_quadratures(projected, [-1, 1]))
with np.testing.assert_raises(ValueError):
    mirror_quadratures(a, [-1, 0])


def flux(j, phi):
    core = 1.5+.01j

    def profile(p):
        scale = .003*(2*np.linalg.norm(p, axis=-1)-1)
        return core+scale*(p[..., 0]-1j*p[..., 1])**j

    waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
    out = solve(waves=waves, irradiance_W_m2=1000, core=core, shell_index=profile,
                radius_nm=142.08, wavelength_nm=532, order=8, radial=10, polar=16, azimuth=33)
    return np.array([out["axial_N"], out["torque_Nm"], out["net_W"]])


for j in (1, 3):
    diff = flux(j, .37)*[-1, 1, 1]-flux(j, np.pi-.37)
    assert np.all(abs(diff) <= [1e-28, 1e-33, 1e-18]) == (j == 3)
