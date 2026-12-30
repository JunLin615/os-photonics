"""A killed source at the bath and the integrated mixed-slab series."""
import numpy as np
from os_photonics.cooling_images import probabilities

times = np.array([.01, .1, .5, 1.])
args = dict(receiver_m=[[0,1]]*3, length_m=1, diffusivity_m2_s=1, ages_s=times, periods=10)
for z in (0., .37, 1.):
    y = probabilities(**args, point_m=[.21, .9, z])
    k = np.pi*(np.arange(50)+.5)
    expected = np.exp(-times[:, None]*k**2)@(2*np.sin(k*z)/k)
    np.testing.assert_allclose(y, expected, atol=2e-15, rtol=0)
with np.testing.assert_raises(ValueError):
    probabilities(**args, point_m=[0, 0, -1])
