"""Exact polynomial action, minimum change and rank loss."""
import numpy as np
from os_photonics.profile_projection import project

rng = np.random.default_rng(51)
x = rng.uniform(-.5, .5, (48, 3))
w = rng.uniform(.1, 1, len(x))
v = x[:, 0]+1j*x[:, 1]**2
args = dict(sites_nm=x, volumes_nm3=w, samples=v, points_nm=x,
            weights_nm3=w, values=v, center_nm=[0, 0, 0], radius_nm=1, degree=3)
np.testing.assert_allclose(project(**args)["effective"], v, atol=1e-14, rtol=0)
values = v+np.exp(2j*x[:, 2])
out = project(**dict(args, values=values))
effective = out["effective"]
poly = x[:, 0]*x[:, 2]**2+2j*x[:, 1]
np.testing.assert_allclose((w*poly)@effective, (w*poly)@values, atol=1e-13, rtol=0)
# The change is orthogonal to every feasible displacement.
np.testing.assert_allclose(np.vdot(w*(effective-v), effective-values), 0, atol=1e-12, rtol=0)
with np.testing.assert_raises(ValueError):
    project(**dict(args, sites_nm=np.zeros_like(x)))
