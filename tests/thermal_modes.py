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

# Unequal rectangular source extents against independent tensor quadrature.
from numpy.polynomial.legendre import leggauss
from os_photonics.thermal_modes import match

nodes, weights = leggauss(18)
offset = np.stack(np.meshgrid(nodes, nodes, nodes), axis=-1).reshape(-1, 3)/2
mass = np.prod(np.meshgrid(weights, weights, weights), axis=0).ravel()/8
centers = np.array([[1., 2., 2.5], [2., 1., 3.5]])
width = np.array([[2., 4., 5.], [.25, 0., 1.]])
fine = (centers[:, None]+offset*width[:, None]).reshape(-1, 3)
data = dict(args, points_m=fine, power_W=np.r_[mass, 2*mass])
q = project(**data)
wide = dict(args, points_m=centers, power_W=[1., 2.], widths_m=width)
np.testing.assert_allclose(project(**wide)["projection_K"], q["projection_K"],
                           atol=1e-16, rtol=1e-12)
np.testing.assert_allclose(project(**dict(wide, widths_m=width[0], points_m=centers[:1],
                                          power_W=[1.]))["basis"][0],
                           mass@q["basis"][:len(mass)], atol=1e-14)
for bad in ([-1, 0, 0], [3, 0, 0], [1, 1], [0, 0, np.nan]):
    try:
        project(**dict(wide, widths_m=bad))
    except ValueError:
        continue
    raise AssertionError("invalid extent")
fit = match(**data, centers_m=centers, deposited_W=[1.5, 1.5], widths_m=width)
np.testing.assert_allclose(fit["power_W"], [1, 2], atol=1e-10)

from os_photonics.thermal_modes import inscribe

# Interior support drops boundary centers and retains positive interior ratios.
sphere = dict(centers_m=[[1., 2., 3.], [2., 3., 4.], [3., 2., 3.], [1., 2., 4.]],
              deposited_W=[2., 1., 3., 0.], center_m=[1., 2., 3.], radius_m=2., side_m=1.)
cubes = inscribe(**sphere)
np.testing.assert_array_equal(cubes["indices"], [0, 1])
np.testing.assert_allclose(cubes["widths_m"], [[1.]*3, [2*(2/np.sqrt(3)-1)]*3])
np.testing.assert_allclose(cubes["deposited_W"], [4., 2.])
assert cubes["omitted_W"] == 3
for change in (dict(radius_m=0.), dict(side_m=0.), dict(deposited_W=[0., 0., 3., 0.])):
    try:
        inscribe(**dict(sphere, **change))
    except ValueError:
        continue
    raise AssertionError(change)
