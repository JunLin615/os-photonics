"""Analytic vacuum dipole checks for the installed cylindrical expansion."""
import numpy as np
from os_photonics.cylindrical_recoil import amplitudes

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
