"""Exact polynomial action, minimum change and rank loss."""
import numpy as np
from os_photonics.profile_projection import project, passive_sites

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

# Match complex epsilon rather than n. The weighted arithmetic index would
# miss the variance of the two real indices.
case = dict(sites_nm=[[0, 0, 0]], volumes_nm3=[2], sampled_index=[1.5+.01j],
            points_nm=[[-.5, 0, 0], [.5, 0, 0]], weights_nm3=[1, 1],
            index=[1.25+.01j, 1.75+.01j], host_index=1.5+.01j,
            degree=0, center_nm=[0, 0, 0], radius_nm=1)
result = passive_sites(**case)
np.testing.assert_allclose(result["indices"]**2, (1.5+.01j)**2+.25**2)
assert result["real_extrapolation"][0] == 0
with np.testing.assert_raises(ValueError):
    passive_sites(**dict(case, index=[1.25-.01j, 1.75+.01j]))
# Matching first moments at closely spaced sites would require gain.
with np.testing.assert_raises(ArithmeticError):
    near = np.vstack([np.eye(3), -np.eye(3)])
    passive_sites(sites_nm=near*.01, points_nm=near, volumes_nm3=np.ones(6),
                  weights_nm3=np.ones(6), sampled_index=np.full(6, 1.5+.01j),
                  index=1.5+.01j*(1+near[:, 0]), host_index=1.5+.01j,
                  degree=1, center_nm=[0, 0, 0], radius_nm=1)
