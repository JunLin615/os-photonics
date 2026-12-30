import numpy as np
from os_photonics.slit_flux import fields, integrate


def flux(v, f):
    return integrate(wavelength_nm=532, v=v, amplitudes=f, width_nm=2000,
                     center_nm=123, order=48)


for u in (0, .7):
    for v in (0, -.31, .62):
        assert abs(flux([v], fields(u, [v], [1j], [2]))-10000) < 1e-10
v = np.array([-.75, -.12, .31, .41])
f = fields(.5, v, [1j, 2, -1, 0], [3, 2j, 0, 1])
k = (v[:, None]-v)/532
kernel = 2000*np.sinc(2000*k)*np.exp(2j*np.pi*123*k)
ex, ey, hx, hy = f.T
exact = (ex@kernel@hy.conj()-ey@kernel@hx.conj()).real
assert abs(exact-flux(v, f)) < 1e-9

from os_photonics.slit_flux import windows

for n in (1, 2, 7):
    v = (np.arange(n)-3)*.11
    f = fields(.4, v, np.arange(n)+1j, np.exp(3j*v))
    first, period = windows(wavelength_nm=532, dv=.11, amplitudes=f,
                            centers_nm=[123, -700], widths_nm=[2000, 532/.11])
    assert abs(first-flux(v, f)) < 1e-8
    assert abs(period-532/.11*sum(np.arange(n)**2+2)) < 1e-8

from os_photonics.slit_flux import correlations, offset_model

freq, weights = correlations(wavelength_nm=532, dv=.11, amplitudes=f)
g, curvature = offset_model(freq=freq, weights=weights, width_nm=2000)
assert abs(g(123)-first) < 1e-9
for h in (3, 30, 300):
    assert abs((g(123-h)+g(123+h))/2-g(123)) <= curvature*h*h/2
