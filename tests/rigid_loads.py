"""Rigid moment, nullspace and rank checks."""
import numpy as np
from os_photonics.rigid_loads import distribute

points = np.array([[1., 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]])
params = dict(source="synthetic", force_N=[0, 0, 8], torque_Nm=[0, 0, 4],
              center_m=[0, 0, 0], points_m=points)
out = distribute(**params)
loads = np.array(out["transfer"]["forces_N"])
np.testing.assert_allclose(loads, np.cross([0, 0, 1], points)+[0, 0, 2], atol=1e-14)
# Adding radial forces preserves rigid work but increases squared load.
np.testing.assert_allclose(np.sum((loads+points)**2), np.sum(loads**2)+4)
for change in [dict(points_m=points*[1, 0, 0]), dict(axes_bench=-np.eye(3))]:
    with np.testing.assert_raises(ValueError):
        distribute(**dict(params, **change))
