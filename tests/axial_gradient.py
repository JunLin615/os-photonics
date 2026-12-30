"""Translated sphere, complex drive and negative spin, common index changes."""
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import axial

args = dict(wavelength_nm=515, irradiance_W_m2=800, direction=[0, 1, 0],
            transverse=[0, 0, 1], spin=-1, counter=.27+.3j)
sphere = dict(radius_nm=80, diameter_cells=4, center_nm=[3, -7, 11])
with session() as run:
    def evaluate(change):
        z = 1.45+.03j+change
        return axial(run, flux_gradients=True, sphere=dict(sphere, n=[z.real, z.imag]), **args)
    result = evaluate(0)
    for key, step in (("real_N", 1.), ("imag_N", 1j)):
        h = 1e-5
        plus, minus = evaluate(h*step), evaluate(-h*step)
        for field, tol in (("axial_N", 1e-29), ("net_W", 1e-20), ("torque_Nm", 1e-35)):
            unit = field.split("_")[-1]
            central = (plus[field]-minus[field])/(2*h)
            np.testing.assert_allclose(result[key[:-1]+unit].sum(), central, atol=tol, rtol=1e-7)
