"""Compare sparse azimuthal first moments against direct solid-angle integration."""
import numpy as np
from os_photonics.cylindrical_recoil import first_moment

rng = np.random.default_rng(36)
m = np.array([1, 2, -5, 0, 4, -4])
u, w = np.polynomial.legendre.leggauss(8)
phi = np.arange(31)*2*np.pi/31
phase = np.exp(1j*np.outer(phi, m))
rho = np.sqrt(1-u*u)
ray = np.stack([np.outer(rho, np.cos(phi)), np.outer(rho, np.sin(phi)),
                np.broadcast_to(u[:, None], (len(u), len(phi)))], axis=2)
z = rng.normal(size=(4, len(u), len(m), 2))
A, B = z[0]+1j*z[1], z[2]+1j*z[3]
for C in (A, B):
    a, b = phase@A, phase@C
    density = np.sum((a.conj()*b).real, axis=2)
    expected = (2*np.pi*w)@np.mean(ray*density[:, :, None], axis=1)
    actual = first_moment(m, u, 2*np.pi*w, A, C)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-13)
single = first_moment([1], u, w, A[:, :1], B[:, :1])
np.testing.assert_array_equal(single[:2], [0, 0])
with np.testing.assert_raises(ValueError):
    first_moment([1, 1], u, w, A[:, :2], B[:, :2])
