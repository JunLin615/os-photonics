"""Analytic vacuum dipole checks for the installed cylindrical expansion."""
import numpy as np
from os_photonics.cylindrical_recoil import amplitudes, circular_flux
from os_photonics.vacuum_stress import integrate

for spin in (-1, 1):
    p = [[1, 0], [0, spin], [0, 0]]
    for x in (0, 103):
        site = dict(center_nm=[x, 0, 11], moment_nm3=p)
        m, u, w, f = amplitudes(moments=[site], wavelength_nm=532,
                                direction=[0, 0, 1], nodes=20, cutoff=20)
        k = 2*np.pi/532
        if x == 0:
            # Transverse x of the implementation is lab -y.
            phase = -1j*spin*np.exp(-1j*k*u*11)*k**2
            np.testing.assert_allclose(f[:, m == spin, 0].ravel(), u*phase, atol=1e-18)
            np.testing.assert_allclose(f[:, m == spin, 1].ravel(), 1j*spin*phase, atol=1e-18)
            np.testing.assert_allclose(f[:, m != spin], 0, atol=1e-18)
        area = w@np.sum(abs(f)**2, axis=2)
        np.testing.assert_allclose(area.sum(), 16*np.pi*k**4/3, rtol=1e-13)
        np.testing.assert_allclose(m@area, spin*area.sum(), rtol=1e-13)

# Prescribed moments need not obey a constitutive relation or power balance.
z = np.array([1, 2, 3])/np.sqrt(14)
x = np.array([2, -1, 0])/np.sqrt(5)
common = dict(moments=[dict(center_nm=[31, 5, -14], moment_nm3=[[130, 42], [-56, 23], [8, 1]]),
                       dict(center_nm=[-8, 25, 19], moment_nm3=[[5, 32], [41, 20], [2, 99]])],
              direction=z, wavelength_nm=532, irradiance_W_m2=1000, nodes=24)
for spin in (-1, 1):
    flux = circular_flux(**common, transverse=x, spin=spin, counter=.2-.6j, cutoff=16)
    result = integrate(**common, polarization=x, jones=np.diag([1, spin])/np.sqrt(2),
                       source="synthetic", counter=[.2, -.6], surface_nm=120, object_nm=40)
    np.testing.assert_allclose([flux["axial_N"], flux["torque_Nm"], flux["net_W"]],
                               [result["longitudinal_N"], z@result["torque_Nm"],
                                result["absorption_nm2"]*1e-15], rtol=2e-11)
    assert 0 < flux["other_W"] < sum(flux["power_W"])
for axis, sign in [(x, 0), (z, 1)]:
    with np.testing.assert_raises(ValueError):
        circular_flux(**common, transverse=axis, spin=sign, counter=1j, cutoff=16)
