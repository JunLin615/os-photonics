"""Check coherent incident conventions and rotated homogeneous force."""
import numpy as np
from os_photonics.vector_shell import solve, surface_stress
from os_photonics.shell_beams import incident

n = 1.5+.01j
args = dict(radius_nm=142.08, wavelength_nm=532, core=n, irradiance_W_m2=1000,
            shell_index=lambda p: np.full(p.shape[:2], n), order=10, radial=14,
            polar=22, azimuth=45)
pol = np.array([1, 1j, 0])/np.sqrt(2)
waves = ([[0, 0, 1], [0, 0, -1]], [pol, 1j*pol])
fixed = solve(**args, spin=1, counter=1j)
pair = solve(**args, waves=waves)
np.testing.assert_allclose(fixed["far_nm"], pair["far_nm"], atol=1e-10)
z = np.array([1., 2., 5.])/np.sqrt(30)
x = np.array([2., -1., 0.])/np.sqrt(5)
p = (x+1j*np.cross(z, x))/np.sqrt(2)
rotated = solve(**args, waves=([z, -z], [p, 1j*p]))
stress = surface_stress(radiation=rotated["radiation"], surface_nm=312, polar=24, azimuth=49)
for out in (rotated, stress):
    np.testing.assert_allclose(out["force_N"], fixed["axial_N"]*z, atol=1e-28, rtol=0)
    np.testing.assert_allclose(out["torque_vector_Nm"], fixed["torque_Nm"]*z, atol=1e-33, rtol=0)
dark = solve(**args, waves=([z, z], [p, -p]))
assert abs(dark["net_W"]) < 1e-36
with np.testing.assert_raises(ValueError):
    incident(([z], [z]), [[0, 0, 0]])
