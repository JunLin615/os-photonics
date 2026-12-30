"""Born limit from the transform of a regular solid harmonic on the ball."""
import numpy as np
from scipy.special import spherical_jn
from os_photonics.graded_sidebands import derivative

R = 142.08
k = 2*np.pi/532
counter = .3-.2j
for spin in (-1, 1):
    m, u, w, field = derivative(radius_nm=R, wavelength_nm=532, core=1, edge=1, spin=spin,
                                counter=counter, harmonics=[1, 4], radial=6, polar=9,
                                azimuth=17, outgoing=7, order=14)
    np.testing.assert_array_equal(m, spin+np.array([-1, 1, -4, 4]))
    for i, j in enumerate([1, 4]):
        amplitude = np.zeros(len(u), complex)
        for sign, gain in [(1, 1), (-1, counter)]:
            d = np.sqrt(2*(1-sign*u))
            q = k*R*d
            amplitude += gain*(-1j*np.sqrt(1-u*u)/d)**j*spherical_jn(j+1, q)/q
        expected = (k*k*R**3/np.sqrt(2))*amplitude[:, None]*np.column_stack(
            (u, np.full_like(u, 1j*spin, dtype=complex)))
        for index in (2*i, 2*i+1):
            np.testing.assert_allclose(field[:, index], expected, atol=1e-7, rtol=0)
