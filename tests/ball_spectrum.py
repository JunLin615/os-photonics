"""Independent product Gauss and periodic integration of monomial spectra."""
import numpy as np
from os_photonics.ball_spectrum import moments, powers, spectrum

u, w = np.polynomial.legendre.leggauss(16)
r, mu, phi = np.meshgrid((u+1)/2, u, np.arange(35)*2*np.pi/35, indexing="ij")
rho = r*np.sqrt(1-mu**2)
p = np.stack([rho*np.cos(phi), rho*np.sin(phi), r*mu], -1).reshape(-1, 3)
volume = (r*r*w[:, None, None]*w[None, :, None]*np.pi/35).ravel()
q = np.array([[0, 0, 0], [.1, -.3, 1.7], [1e-7, 0, 0], [3, 2, -1]])
basis = np.prod(p[:, None, :]**np.array(powers(6)), axis=2)
expected = (np.exp(-1j*q@p.T)*volume)@basis
np.testing.assert_allclose(moments(q, 6), expected, atol=2e-14, rtol=2e-14)
rng = np.random.default_rng(351)
coeff = rng.standard_normal((basis.shape[1], 2))+1j*rng.standard_normal((basis.shape[1], 2))
ix = rng.choice(len(p), 400, replace=False)


def fit(indices):
    return spectrum(points_nm=5*p[indices], radius_nm=5, weights=volume[indices],
                    density=basis[indices]@coeff, wavevectors_per_nm=q/5, degree=6)


np.testing.assert_allclose(fit(ix)[0], 125*expected@coeff, rtol=1e-12)
with np.testing.assert_raises(ArithmeticError):
    fit(ix[:60])
