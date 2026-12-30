"""Slope, tangent noise balls, absent sensitivity and invalid covariance."""
import numpy as np
from os_photonics.drift_plan import compare

case = dict(predictions=[[0, 0], [5, 5]], covariance=np.eye(2), coefficients=[1, 1],
            training=1, shifts=[-1, 1], radius=1.5, tolerance=1e-10)
r = compare(**case)
assert r["training"]["status"] == "unresolved" and r["drift"]["status"] == "overlap"
np.testing.assert_allclose(r["score"], 1/np.sqrt(2))
assert compare(**dict(case, coefficients=[0, 1]))["score"] == 0
assert compare(**dict(case, radius=.1))["drift"]["status"] == "separated"
for bad in [dict(shifts=[0]), dict(covariance=[[1, 1], [0, 1]]), dict(training=2)]:
    with np.testing.assert_raises(ValueError):
        compare(**dict(case, **bad))
# The training subproblem excludes every held coefficient.
wide = dict(case, predictions=[[0]*4, [5]*4], covariance=np.eye(4), coefficients=[1, 2, 3, 4])
assert compare(**wide)["training"] == r["training"]
