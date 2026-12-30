import numpy as np
from os_photonics.cooling_points import reset_weight

x = np.array([0., 1., 10., 100.])
np.testing.assert_allclose(reset_weight(x, 1e16), np.exp(-x), rtol=2e-14)
np.testing.assert_allclose(reset_weight(x[1:], 1e-16), -np.expm1(-x[1:])/x[1:], rtol=2e-14)
for s in (.001, 1., 5., 80.):
    same = s/np.expm1(s)
    np.testing.assert_allclose(reset_weight([s, np.nextafter(s, 0.)], s), same, rtol=3e-14)
    assert abs(reset_weight(0., s)-1) < 1e-14
