"""Signed selection, energy/torque weights and overlap guard."""
import numpy as np
from os_photonics.cylindrical_recoil import winding_increment
from os_photonics.vacuum_stress import azimuthal_recoil

args = dict(wavelength_nm=532, direction=[0, 0, 1], nodes=16, irradiance_W_m2=1000)
omega = 2*np.pi*299792458/532e-9
for s in (-1, 1):
    moments = [dict(center_nm=[92, 12, 0], moment_nm3=[[10, 0], [0, 10*s], [0, 0]])]
    fft = azimuthal_recoil(**args, moments=moments, spin=s, azimuths=65)
    m = np.array(fft["m"])
    power = np.array(fft["scattering_nm2"])*1e-15
    for first in (False, True):
        row = winding_increment(**args, difference_moments=moments, cutoff=12, winding=3*s,
                                first_only=first)
        keep = np.isin(m*s, [2, 4] if first else [2, 4, 5, 7, 8, 10, 11])
        other = power[keep].sum()
        np.testing.assert_allclose(row["other_W"], other, atol=0, rtol=1e-12)
        assert row["net_W"] == -row["other_W"]
        np.testing.assert_allclose(row["torque_Nm"]*omega, -m[keep]@power[keep], rtol=1e-12)
        np.testing.assert_allclose(row["omitted_W"], power[~keep].sum(), rtol=1e-12)
        assert abs(row["axial_N"]) < 1e-12*other/299792458

for j in (0, 1, -2, 12):
    with np.testing.assert_raises(ValueError):
        winding_increment(**args, difference_moments=moments, cutoff=12, winding=j)
