"""Check analytic angular/radial moments by tensor Gauss quadrature."""
import numpy as np
from os_photonics.graded_sensitivity import quadrature
from os_photonics.shell_weights import adjust, _moment

p, w = quadrature(2., 10, 12, 21)
x = p/2
for power in (1, 3):
    ramp = np.maximum(0, 2*np.linalg.norm(x, axis=1)-1)**power
    for a in ((0, 0, 0), (0, 2, 4), (2, 2, 2), (0, 0, 8)):
        observed = (w*ramp)@np.prod(x**a, axis=1)/8
        np.testing.assert_allclose(observed, _moment(a, power), rtol=1e-12, atol=0)

# Single orbit, one constant moment. Cap can obstruct matching.
points = np.array([[1., 0, 0], [0, 1., 0], [0, 0, 1.], [-1., 0, 0], [0, -1., 0], [0, 0, -1.]])
volume = _moment((0, 0, 0), 3)
case = dict(points_nm=points, volumes_nm3=np.full(6, volume/12),
            radius_nm=1., degrees=[0], power=3)
fit = adjust(**case, cap=3)
assert fit["orbits"] == 1 and fit["relative_residual"] < 1e-10
np.testing.assert_allclose(fit["factors"], 2, rtol=1e-10)
assert abs(adjust(**case, cap=1)["relative_residual"]-.5) < 1e-12
for bad in (dict(cap=0), dict(degrees=[3]), dict(power=0), dict(radius_nm=.8)):
    with np.testing.assert_raises(ValueError):
        adjust(**(dict(case, cap=3) | bad))
