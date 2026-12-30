"""Independent exterior stress for complex off-axis dipoles under opposed fields."""
import numpy as np
from os_photonics.cylindrical_recoil import jones_flux, circular_flux
from os_photonics.vacuum_stress import integrate

z = np.array([1, 2, 5])/np.sqrt(30)
x = np.array([2, -1, 0])/np.sqrt(5)
args = dict(direction=z, wavelength_nm=532, irradiance_W_m2=1000,
            moments=[dict(center_nm=[40, -30, 7], moment_nm3=[[1, 2], [7, 3], [1, 1]]),
                     dict(center_nm=[0, 21, 9], moment_nm3=[[4, 6], [9, 0], [0, 1]])])
grid = dict(**args, transverse=x, nodes=20, cutoff=20)
for s in (-1, 1):
    pair = np.array([1, 1j*s])/np.sqrt(2)
    circular = circular_flux(**grid, spin=s, counter=.8j)
    general = jones_flux(**grid, forward=pair, reverse=.8j*pair)
    for key in ("axial_N", "torque_Nm", "net_W"):
        np.testing.assert_allclose(circular[key], general[key], rtol=1e-12, atol=0)

a, b = np.array([2j, 1])/np.sqrt(5), np.array([1, -1j])/np.sqrt(2)
q = .3-.7j
out = jones_flux(**grid, forward=a, reverse=q*b)
stress = integrate(**args, source="synthetic", polarization=x, object_nm=80, surface_nm=170,
                   counter=[q.real, q.imag], nodes=28, jones=np.stack([a.real, a.imag], axis=1),
                   counter_jones=np.stack([b.real, b.imag], axis=1))
np.testing.assert_allclose([out["axial_N"], out["torque_Nm"], out["net_W"]],
                           [stress["longitudinal_N"], z@stress["torque_Nm"],
                            stress["absorption_nm2"]*1e-15], rtol=1e-10, atol=0)
with np.testing.assert_raises(ValueError):
    jones_flux(**grid, forward=[0, 1], reverse=[1, np.nan])
