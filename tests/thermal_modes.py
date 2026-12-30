"""Explicit anisotropic grid Laplacian and point-load adjoint."""
import numpy as np
from os_photonics.thermal_modes import project

length = np.array([3., 4., 5.])
shape = [4, 5, 6]
step = length/shape
points = (np.indices(shape).reshape(3, -1).T+.5)*step
power = np.arange(len(points), dtype=float)**2
args = dict(points_m=points, power_W=power, lengths_m=length, origin_m=[0]*3,
            conductivity_W_mK=2, modes=[[0, 0, 0], [3, 1, 0], [1, 4, 5]])
out = project(**args, shape=shape)
op = np.zeros((len(power), len(power)))
for axis, n in enumerate(shape):
    diff = np.diff(np.eye(n), axis=0)
    lap = diff.T@diff
    if axis == 2:
        lap[0, 0] += 2
    factors = [np.eye(i) for i in shape]
    factors[axis] = lap/step[axis]**2
    op += np.kron(np.kron(*factors[:2]), factors[2])
temperature = np.linalg.solve(op, power/(2*step.prod()))
np.testing.assert_allclose(temperature@out["basis"]/len(points), out["projection_K"],
                           atol=1e-10, rtol=1e-10)
direct = project(**dict(args, points_m=[length/2], power_W=[1.]))
np.testing.assert_allclose(direct["projection_K"][0], np.sqrt(.5)/(120*(np.pi/10)**2))
try:
    project(**dict(args, points_m=[length/2], power_W=[1.]), shape=shape)
except ValueError:
    pass
else:
    raise AssertionError("off-center source")
