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
