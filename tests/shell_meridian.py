"""Independent full-volume reciprocal derivative and azimuth rotation."""
import numpy as np
from os_photonics.graded_interior import electric
from os_photonics.graded_sidebands import derivative
from os_photonics.shell_meridian import grid, receiver, readout, rotate

r, n = 142.08, 1.5+.01j
p, w = grid(r, 6, 8)
np.testing.assert_allclose(w.sum(), 4*np.pi*r**3*(1-.5**3)/3)
args = dict(radius_nm=r, core=n, wavelength_nm=532)
mu = np.polynomial.legendre.leggauss(4)[0]
h = receiver(**args, points_nm=p, weights_nm3=w, cosines=mu, azimuth=19, order=10)
for spin in (-1, 1):
    f = electric(**args, edge=n, points_nm=p, counter=1j,
                 jones=np.array([1, 1j*spin])/np.sqrt(2), order=10)
    m, _, _, ref = derivative(**args, edge=n, counter=1j, spin=spin, harmonics=[2],
                              radial=6, polar=8, azimuth=19, outgoing=4, order=10,
                              radial_profile=lambda t: np.maximum(0, 2*t-1))
    g = (2*np.linalg.norm(p, axis=1)/r-1)*(p[:, 0]/r)**2
    for i, j in enumerate((-2, 2)):
        modes, fields = readout(kernel=h, core=n, spin=spin, winding=j, delta_index=g,
                                electric_terms=f[None])
        assert modes == [m[i]]
        np.testing.assert_allclose(fields[0], 2*ref[:, i], atol=1e-11, rtol=1e-10)
    with np.testing.assert_raises(ValueError):
        readout(kernel=h[:, :, :2], core=n, spin=spin, winding=2, delta_index=g, electric_terms=f[None])
np.testing.assert_allclose(rotate([[1, 0, 0]], 1, [np.pi/2]), [[[0, 1j, 0]]], atol=1e-15)
