"""High-order angular, radial and incident-field checks. #1110 comment 8236605751."""
from math import comb
import numpy as np
from os_photonics.graded_interior import electric
from os_photonics.winding_green import _basis, _det, _waves, solve

r, wave, core = 176, 461, 1.5+.01j
u = np.polynomial.legendre.leggauss(34)[0]
rho = np.sqrt(1-u*u)
unit = np.column_stack([rho, 0*u, u])
points = np.vstack([[[0, 0, 0]], .5*r*unit, .99*r*unit, np.eye(3)*r])
phase = np.exp(2j*np.pi*points[:, 2]/wave)
t = np.linspace(.5, 1, 37)*r*(2*np.pi/wave)
for n in (17, 19):
    for spin in (-1, 1):
        pol = np.array([1, 1j*spin])/np.sqrt(2)
        field = electric(points_nm=points, radius_nm=r, wavelength_nm=wave,
                         core=1, edge=1, jones=pol, counter=1j, order=n)
        expected = (phase+1j*phase.conj())[:, None]*np.r_[pol, 0]
        np.testing.assert_allclose(field, expected, atol=1e-10, rtol=0)

        y, grad, _ = _basis(np.array([n]), spin*n, u)
        norm = np.sqrt((2*n+1)*comb(2*n, n)/(4*np.pi))/2**n
        model = (-1 if spin == 1 else 1)**n*norm*rho**n
        exact = (model/rho)[:, None]*np.column_stack([u, 1j*spin+0*u])*np.sqrt(n/(n+1))
        np.testing.assert_allclose(y[0], model, atol=1e-11, rtol=0)
        np.testing.assert_allclose(grad[0], exact, atol=1e-11, rtol=0)

    for magnetic in (False, True):
        waves = _waves(np.arange(1, n+1), t, core, magnetic)
        # j_l(z)y'_l(z)-j'_l(z)y_l(z) = 1/z².
        ratio = _det(*waves)*core**(1 if magnetic else 3)/1j
        np.testing.assert_allclose(ratio, 1, atol=1e-11, rtol=0)

args = dict(radius_nm=r, wavelength_nm=wave, core=core, spin=1,
            counter=1, winding=8, radial=32, polar=30, degrees=2,
            cosines=[0.], delta_index=lambda x, u: .001*(x*np.sqrt(1-u*u))**8)
for order in (16, 20):
    with np.testing.assert_raises(ValueError):
        solve(order=order, **args)
a = solve(order=17, **args)
assert a["modes"] == [9, 17]
assert np.linalg.norm(a["far_nm"][1]) > 0
