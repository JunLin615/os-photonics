"""Quadrature pair forms one winding and can null one signed sideband."""
import numpy as np
from os_photonics.shell_profile import perturbation, superpose

terms = [(1, 0, 1), (1, 90, 1j)]
p = np.array([[.6, .8, 0], [0., 0., 0.], [.25, 0., 0.]])
np.testing.assert_allclose(perturbation(p, terms), [.6+.8j, 0, 0], atol=1e-15)
for spin in (-1, 1):
    m = np.array([spin+1, spin-1])
    field = np.ones((3, 2, 2), complex)
    parts, total = superpose(m, field, spin, terms)
    np.testing.assert_allclose(total[:, 0], 2, atol=1e-15)
    np.testing.assert_allclose(total[:, 1], 0, atol=1e-15)
    np.testing.assert_allclose(np.sum(abs(parts)**2, axis=0), 2)
    with np.testing.assert_raises(ValueError):
        superpose(m, field, spin, [(3, 0, 1)])
for bad in ([], [(0, 0, 1)], [(2, np.inf, 1)], [(1, 0, 1j*np.inf)]):
    with np.testing.assert_raises(ValueError):
        perturbation(p, bad)
