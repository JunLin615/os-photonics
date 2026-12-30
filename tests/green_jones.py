"""Standing-wave inversion, analytic phase extrema and zero illumination."""
import numpy as np
from os_photonics.green_jones import basis, illuminate, phase_bounds
from os_photonics.green_stress import radiation
from os_photonics.vector_shell import surface_stress

data = basis(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
             harmonics={1: lambda r, u: .003*(2*r-1)*r*np.sqrt(1-u*u)},
             order=7, polar=16, radial=16, degrees=2, irradiance_W_m2=1000)
for (spin, ratio), model in data.items():
    pair = np.array([1, 1j*spin])/np.sqrt(2)
    a = illuminate(channels=data, forward=pair, reverse=ratio*pair, degree=2)
    b = radiation(expansion=model, degree=2)
    np.testing.assert_allclose(a["power_W"], b["power_W"], atol=0, rtol=1e-12)
    def flux(row):
        return surface_stress(radiation=row["radiation"], surface_nm=300, polar=20,
                              azimuth=41, energy=True)["net_W"]
    np.testing.assert_allclose(flux(a), flux(b), atol=1e-24)
zero = illuminate(channels=data, forward=[0, 0], reverse=[0, 0], degree=2)
assert not zero["power_W"].any()
assert flux(zero) == 0
with np.testing.assert_raises(ValueError):
    illuminate(channels=data, forward=[1, 0], reverse=[0, np.inf], degree=1)

samples = np.array([[3, 0], [2, -1], [1, 0], [2, 1]])
np.testing.assert_allclose(phase_bounds(samples, 0, 4), [[1, -1], [3, 1]])
np.testing.assert_allclose(phase_bounds(samples, 2*np.pi, np.pi/6),
                           [[2+np.sqrt(3)/2, -.5], [3, .5]])
np.testing.assert_allclose(phase_bounds(samples, np.pi/2, 0), [[2, -1], [2, -1]])
with np.testing.assert_raises(ValueError):
    phase_bounds(samples, 1, -.1)

# Original j=3 fourth-order registration cannot fit m=13.
for order in (10, 12):
    with np.testing.assert_raises_regex(ValueError, "all generated modes"):
        basis(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
              harmonics={3: lambda r, u: .003*np.exp(3j*np.deg2rad(21))*(2*r-1)
                         *(r*np.sqrt(1-u*u))**3},
              order=order, polar=2*order+2, radial=2*order+4, degrees=4,
              irradiance_W_m2=1000)
