"""Analytic single-site substitutions in watts."""
import numpy as np
from os_photonics.heat_increment import split

# k = 1/nm, incident power per nm² = 1 W.
def field(t):
    return [[0, t*1j, 0]]


case = dict(volumes_nm3=[1], wavelength_nm=2*np.pi, irradiance_W_m2=1e18,
            continuum_delta_W=3, uniform_index=1+.5j, point_indices=[2+.5j],
            fitted_indices=[3+.5j], exact_base=field(1), exact_final=field(2),
            solved_base=field(3), solved_final=field(5))
# Successive increments 3, 8-1, 12-1, 48-9, 75-9.
np.testing.assert_allclose(list(split(**case).values()), [4, 4, 28, 27])
for change in (dict(solved_final=field(np.nan)), dict(wavelength_nm=0),
               dict(point_indices=[]), dict(volumes_nm3=[-1])):
    with np.testing.assert_raises(ValueError):
        split(**dict(case, **change))
