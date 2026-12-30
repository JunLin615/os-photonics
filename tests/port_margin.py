"""Closed-form real and complex margins after a prescribed null."""
import numpy as np
from os_photonics.port_margin import design

args = dict(reject=[1., 0., 0.], gain_error=0., field_error=0.)
a = [[3j, 0, 0]]
b = [[1, 1j, 3], [1, 1j, -1]]
# The nearest point on the projected segment is [0,i,0].
result = design(first=a, second=b, **args)
np.testing.assert_allclose(result["mode"], [0, 1j, 0], atol=1e-12)
np.testing.assert_allclose([result["lower"], result["upper"]], 1., atol=1e-12)
# Each complex multiplier shifts the in-phase projection by at
# most 10% of the projected amplitude. The additive field uses the
# full original norm, including the suppressed component.
z = np.exp(1j*.87)
result = design(first=[[1, z, 0]], second=[[3, 2*z, 0]],
                reject=[1, 0, 0], gain_error=.1, field_error=.02)
expected = 1-.3-.02*(np.sqrt(2)+np.sqrt(13))
np.testing.assert_allclose([result["lower"], result["upper"]], expected, atol=1e-12)
assert design(first=a, second=a, **args)["status"] == "unresolved"
with np.testing.assert_raises(ValueError):
    design(first=a, second=b, iterations=0, **args)

# A triangle with the origin's projection strictly inside, plus a
# redundant exterior point. Check the margin independently.
data = [[0, 1j, z] for z in (2, -.5+1j, -1-1j, 3)]
result = design(first=a, second=data, corrective=True, **args)
np.testing.assert_allclose([result["lower"], result["upper"]], 1., atol=1e-12)
np.testing.assert_allclose(result["mode"], [0, 1j, 0], atol=1e-12)
