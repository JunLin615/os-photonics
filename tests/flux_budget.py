"""Explicit signed recoil of two non-carrier increments."""
import numpy as np
from os_photonics.flux_budget import decompose

args = dict(m=[-2, 1], mu=[.5], weights=[2], spin=1, wavelength_nm=500,
            irradiance_W_m2=1e18)
states = dict(base=([0, 0], [[[0, 0], [1, 0]]]),
              left=([1, 2], [[[1j, 0], [2, 0]]]),
              right=([2, 2], [[[-1j, 0], [2, 0]]]))
out = decompose(**args, states=states)
c = 299792458
omega = 2*np.pi*c/500e-9
scale = np.array([c, omega, 1, 1])
np.testing.assert_allclose(out["values"]*scale, [[-1, -2, -2, 0], [-6, -1, -7, 2],
                                               [-5, 0, -6, 2]], atol=1e-14)
np.testing.assert_allclose(out["cross"][0]["value"]*scale, [4, -16, 8, -8])
np.testing.assert_allclose(out["closure"]*scale, 0, atol=1e-14)
try:
    decompose(**dict(args, m=[1, 1]), states=states)
except ValueError:
    pass
else:
    raise AssertionError("duplicated mode")
