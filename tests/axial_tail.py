"""Absolute tail envelope for two phased vacuum dipole arrays."""
import numpy as np
from os_photonics.cylindrical_recoil import axial_tail, amplitudes

p = np.array([[78, 14, 22], [-109, 30, 50]])
a = np.array([[1j, 2, 0], [1, 0, 1-2j]])
b = np.array([[1, 2, 0], [3j, 1j, 1]])
args = dict(wavelength_nm=461, direction=[0, 0, 1])
both = dict(**args, forward_nm3=a, reverse_nm3=b, irradiance_W_m2=1000)
for cutoff in (2, 7, 10):
    bound = axial_tail(**both, points_nm=p, cutoff=cutoff)
    assert bound["net_W"] == bound["other_W"] > 0
    for phi in np.arange(7)*2*np.pi/7:
        moments = [dict(center_nm=r, moment_nm3=np.c_[v.real, v.imag])
                   for r, v in zip(p, a+b*np.exp(1j*phi))]
        m, mu, w, f = amplitudes(**args, moments=moments, nodes=24, cutoff=24)
        tail = abs(m) > cutoff
        power = 1e-15*w@np.sum(abs(f[:, tail])**2, axis=2)
        assert 0 < power.sum() <= bound["net_W"]
        assert power.sum()/299792458 <= bound["axial_N"]
        assert abs(m[tail])@power/(299792458*2*np.pi*1e9/461) <= bound["torque_Nm"]
assert not any(axial_tail(**both, points_nm=p*[0, 0, 1], cutoff=1).values())
for bad in (p*1000, p[:1], p*np.nan):
    with np.testing.assert_raises(ValueError):
        axial_tail(**both, points_nm=bad, cutoff=2)
