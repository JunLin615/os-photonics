import numpy as np
from os_photonics.drift_direction import compare

case = dict(predictions=[[0]*4, [10, 10, 0, 0]], covariance=np.eye(4),
            coefficients=np.vstack([np.eye(2)]*2), training=2, shift=1., tolerance=1e-9)
for radius, status in ((.25, "separated"), (.5, "overlap"), (1/np.sqrt(8), "unresolved")):
    r = compare(**case, radius=radius)
    assert r["status"] == status
    np.testing.assert_allclose([r["drift_lower"], r["drift_upper"]], 1/np.sqrt(2))
r = compare(**dict(case, shift=8), radius=3.)
assert r["drift_upper"] > r["drift_lower"] and r["status"] == "unresolved"

from os_photonics.drift_direction import repeated

cov = repeated(covariance=np.eye(4), training=2, repeats=[2, 8], shared=[.5, 1.])
np.testing.assert_array_equal(cov, np.diag([.75, .75, 1., 1.]))
with np.testing.assert_raises(ValueError):
    repeated(covariance=np.ones((4, 4)), training=2, repeats=[1, 2], shared=[0., 0.])
