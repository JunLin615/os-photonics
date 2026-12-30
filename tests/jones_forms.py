"""Four-component Hermitian responses and unconstrained split extrema."""
import numpy as np
from os_photonics.green_jones import basis, axial_forms, axial_extrema, axial_flux, illuminate

channels = basis(radius_nm=142.08, wavelength_nm=532, order=6, core=1.5+.01j,
                 harmonics={2: lambda r, u: .001*(2*r-1)*(1-u*u)}, degrees=2,
                 radial=10, polar=12, irradiance_W_m2=1000)
forms = axial_forms(channels=channels, degree=2)
limits = axial_extrema(forms=forms, squared_norm=2)
for name, tolerance in zip(forms, (1e-28, 1e-33, 1e-18, 1e-20)):
    bounds = limits[name]["bounds"]
    for k, v in enumerate(limits[name]["inputs"]):
        np.testing.assert_allclose(np.vdot(v, v), 2, atol=1e-14, rtol=0)
        out = illuminate(channels=channels, forward=v[:2], reverse=v[2:], degree=2)
        value = axial_flux(radiation=out["radiation"])[name]
        assert abs(bounds[k]-value) <= tolerance
    assert bounds[0] <= bounds[1]
with np.testing.assert_raises(ValueError):
    axial_extrema(forms=forms, squared_norm=0)
forms["axial_N"][0, 1] += 1j
with np.testing.assert_raises(ValueError):
    axial_extrema(forms=forms, squared_norm=2)
