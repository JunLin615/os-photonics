"""Analytic axial electric dipole, scaling, batch and invalid inputs."""
import numpy as np
from os_photonics.dipole_modes import project

p = 1.7-1.2j
args = dict(points_nm=[[0, 0, 0]], moments_nm3=[[0, 0, p]],
            wavelength_nm=491, order=7, polar=13, azimuth=31)
out = project(**args)
coefficient = (2*np.pi/491)**2*p*np.sqrt(8*np.pi/3)
expected = coefficient*((out["l"] == 1) & (out["m"] == 0))
np.testing.assert_allclose(out["U_nm"], expected, rtol=1e-11, atol=1e-13*abs(coefficient))
np.testing.assert_allclose(out["V_nm"], 0., atol=1e-13*abs(coefficient))
batch = np.tile(np.asarray(args["moments_nm3"]), (2, 3, 1, 1))
batch[0] *= -1j
modes = project(**dict(args, moments_nm3=batch))
np.testing.assert_allclose(modes["U_nm"][0], -1j*modes["U_nm"][1], atol=1e-18)
for bad in (dict(polar=7), dict(azimuth=14), dict(points_nm=[[0,0,1j]]), dict(moments_nm3=[])):
    with np.testing.assert_raises(ValueError):
        project(**dict(args, **bad))
