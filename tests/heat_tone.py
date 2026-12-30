"""Static limit and independent sine-series slab reconstruction."""
import numpy as np
from os_photonics.heat_tone import kernels

z = np.array([0, .13, .37, .8, 1.])
params = dict(depth_m=z, thickness_m=1., area_m2=2., conductivity_W_mK=3., capacity_J_m3K=5.)
static = np.stack([z*(1-z/2), z])/6
for f in (0., 1e-16):
    np.testing.assert_allclose(kernels(**params, frequency_Hz=f), static, atol=1e-15, rtol=0)

# Dirichlet-Neumann sine eigenfunctions. Subtract the static tail
# analytically for faster convergence at the insulated face.
for f in (.1, 10.):
    v = np.arange(4096)
    a = (v+.5)*np.pi
    coefficients = 1/(3*a*a+2j*np.pi*f*5)-1/(3*a*a)
    modes = np.stack([1/a, (-1.)**v])
    ref = static+(modes*coefficients)@np.sin(np.outer(a, z))
    np.testing.assert_allclose(kernels(**params, frequency_Hz=f), ref, atol=3e-12, rtol=0)
assert np.isfinite(kernels(**params, frequency_Hz=1e12)).all()
for bad in (dict(frequency_Hz=-1), dict(depth_m=[-1]), dict(area_m2=0)):
    with np.testing.assert_raises(ValueError):
        kernels(**(dict(params, frequency_Hz=1.) | bad))
