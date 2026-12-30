"""A constant rational gate and a quadratic with an interior maximum."""
import numpy as np
from os_photonics.clock_hull import ranges

m = dict(radius=.2, coeff=np.zeros((2, 1, 6)), error_K=np.zeros((2, 1)),
         divided=np.array([True, False]))
m["coeff"][0, 0, :2] = [3, 3]
m["coeff"][1, 0, :3] = [1, 0, -1]
q = ranges(model=m, offsets=(-.2, .2), panels=2)
np.testing.assert_allclose(q["lower_K"][:, 0], [3, .96])
np.testing.assert_allclose(q["upper_K"][:, 0], [3, 1])
assert ranges(model=m, offsets=(-.2, .2))["upper_K"][1, 0] > 1
with np.testing.assert_raises(ValueError):
    ranges(model=m, offsets=(-.3, .2))
