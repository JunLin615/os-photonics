"""Independent phase shift and FFT for two weighted rings, negative spin."""
import numpy as np
from os_photonics.modal_translation import translated_power

orders = np.arange(-20, 21)
u = np.array([.2, -.6])
p = np.array([2e-6, 5e-7])
args = dict(incident_order=-1, orders=orders, wavelength_nm=445,
            polar_cosines=u, ring_power_W=p)
pi = np.arccos(np.longdouble(-1))
a = np.arange(129)*2*pi/129
for offset in ([0, 0], [121, -33], [-33, -121]):
    phase = (2*pi/445)*np.outer(np.sqrt(1-u*u), np.array(offset)@[np.cos(a), np.sin(a)])
    f = np.fft.fft(np.exp(-1j*(phase+a)), axis=1)/len(a)
    result = translated_power(**args, offset_nm=offset)
    # Bound the FFT error in amplitude before squaring weak sidebands.
    direct = np.exp(-1j*(phase+a))@np.exp(-1j*np.outer(a, orders))/len(a)
    np.testing.assert_allclose(f[:, orders], direct, rtol=0, atol=1e-15)
    np.testing.assert_allclose(result, p@abs(direct)**2, rtol=1e-12, atol=1e-30)
    np.testing.assert_allclose([result.sum(), orders@result], [p.sum(), -p.sum()], rtol=1e-13)
with np.testing.assert_raises(ValueError):
    translated_power(**dict(args, orders=[1, 1]), offset_nm=[0, 0])
