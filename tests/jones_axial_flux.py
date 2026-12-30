"""Analytic axial moment sums versus vacuum traction on general radiated fields."""
import numpy as np
from os_photonics.green_jones import axial_flux
from os_photonics.vector_shell import surface_stress

rng = np.random.default_rng(91)
for n in (1, 4):
    coeff = rng.normal(size=(2, n*(n+2)))+1j*rng.normal(size=(2, n*(n+2)))
    waves = ([[0, 0, 1], [0, 0, -1]], [[1, .25j, 0], [.2+.1j, -.6j, 0]])
    data = dict(order=n, radius_nm=150, wavelength_nm=500, irradiance_W_m2=1000,
                waves=waves, U_nm=coeff[0], V_nm=coeff[1], counter=0, spin=1)
    result = axial_flux(radiation=data)
    exact = surface_stress(radiation=data, surface_nm=310, polar=22, azimuth=45, energy=True)
    difference = np.abs([result["axial_N"]-exact["force_N"][2],
                         result["torque_Nm"]-exact["torque_vector_Nm"][2],
                         result["net_W"]-exact["net_W"]])
    assert np.all(difference <= [1e-28, 1e-33, 1e-18])
    with np.testing.assert_raises(ValueError):
        axial_flux(radiation=dict(data, waves=(waves[0][::-1], waves[1])))

from os_photonics.green_jones import spin_budget

budget = dict(spin=1, wavelength_nm=532, order=15, symmetry=3,
              torque_Nm=0., net_W=16., other_W=1.)
assert spin_budget(**budget)["status"] == "incompatible"
assert spin_budget(**budget, errors=(0, 1, 0))["status"] == "unresolved"
with np.testing.assert_raises(ValueError):
    spin_budget(**dict(budget, symmetry=2))
