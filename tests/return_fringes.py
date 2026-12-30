"""Exact quadratic correlation envelope with rapidly varying phase."""
import numpy as np
from os_photonics.return_fringes import prepare, evaluate

model = prepare(correlations=lambda h:[.4,.01j*h,.03*(h-1)**2], thickness_nm=[1,2],
                rate_rad_nm=1234.,nodes=3)
h = np.linspace(1,2,101)
value = .4-.01*h*np.sin(1234*h)+.03*(h-1)**2*np.cos(2468*h)
np.testing.assert_allclose(evaluate(model,h), value, rtol=0, atol=1e-14)
with np.testing.assert_raises(ValueError):
    evaluate(model,[.99])

from os_photonics.return_fringes import curvature, path_error

assert curvature(model) >= 4*1234**2*.03
case = dict(angle_deg=45.,polarization="s",wavelength_nm=600.,indices=[1.5],
            substrate_n=1.5,slope_nm_mm=[0.],width_mm=2.,waist_mm=.3,
            thickness_nm=[499500,500500],panels=8,nodes=16,disk_nm=2500.)
a = path_error(**case)
b = path_error(**dict(case,panels=16))
assert a["gauss"] == 2**16*b["gauss"] and a["interpolation"] == b["interpolation"]
with np.testing.assert_raises(ValueError):
    path_error(**dict(case,thickness_nm=[100000,500500]))
