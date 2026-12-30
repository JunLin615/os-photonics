"""Helicity, far-field convention, energy and iteration checks."""
import numpy as np
from os_photonics import solve
from os_photonics.vector_shell import solve as shell

args = dict(radius_nm=100, wavelength_nm=488, core=1.42, counter=.5-.4j, spin=-1,
            irradiance_W_m2=200, order=9, radial=10, polar=16, azimuth=35)
u = np.polynomial.legendre.leggauss(args["polar"])[0]
out = shell(**args, shell_index=lambda p: np.full(p.shape[:2], args["core"]))
mie = solve(dict(task="mie", n=[1.42, 0], radius_nm=100, wavelength_nm=488,
                 counter=dict(amplitude=[.5, -.4]), max_order=9,
                 force_irradiance_W_m2=200, angles_deg=np.rad2deg(np.arccos(u)).tolist()))
standing = mie["result"]["standing"]
s = np.array([[complex(*a["S2"]), -1j*complex(*a["S1"])] for a in standing["angular"]])
phi = np.arange(35)*2*np.pi/35
target = (1j*488/(2*np.pi*np.sqrt(2)))*np.exp(-1j*phi[:, None])*s[:, None, :]
np.testing.assert_allclose(out["far_nm"], target, atol=2e-9, rtol=2e-10)
np.testing.assert_allclose(out["axial_N"], standing["longitudinal_N"], rtol=1e-10)
assert out["heat_W"] == 0 and abs(out["net_W"]) < 1e-23 and abs(out["torque_Nm"]) < 1e-38
assert out["m"][out["power_W"].argmax()] == -1
with np.testing.assert_raises(ValueError):
    shell(**args, shell_index=lambda p: p[..., 0])
with np.testing.assert_raises(ArithmeticError):
    shell(**args, shell_index=lambda p: 1.42+.001*p[..., 0], max_iterations=1)

# Scattered near field and incident field stress with negative spin.
from os_photonics.vector_shell import surface_stress

stress = surface_stress(radiation=out["radiation"], surface_nm=183, polar=24, azimuth=49)
np.testing.assert_allclose(out["force_N"], stress["force_N"], atol=1e-31, rtol=1e-12)
np.testing.assert_allclose(out["torque_vector_Nm"], stress["torque_vector_Nm"],
                           atol=1e-38, rtol=1e-12)
with np.testing.assert_raises(ValueError):
    surface_stress(radiation=out["radiation"], surface_nm=100, polar=24, azimuth=49)
