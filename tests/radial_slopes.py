"""Independent complex material derivative of homogeneous Mie scattering."""
import numpy as np
from os_photonics import solve
from os_photonics.graded_sensitivity import radial_slopes

angles = [0, 37, 90, 171, 180]
args = dict(radius_nm=107, wavelength_nm=488)
host = 1.46+.02j
h = 1e-5
direction = .43-.22j


def amplitude(d):
    n = host+d*direction
    out = solve(dict(**args, task="mie", n=[n.real, n.imag], max_order=12,
                     angles_deg=angles, force_irradiance_W_m2=1000,
                     counter=dict(amplitude=[.4, -.7])))["result"]["standing"]
    return np.array([[complex(*v[k]) for k in ("S1", "S2")] for v in out["angular"]])


result = radial_slopes(**args, host=host, counter=.4-.7j, cosines=np.cos(np.deg2rad(angles)),
                       radial=7, polar=10, azimuth=19, index_profile=lambda r: r*0+direction)
np.testing.assert_allclose(result, (amplitude(h)-amplitude(-h))/(2*h), atol=2e-9, rtol=1e-9)
