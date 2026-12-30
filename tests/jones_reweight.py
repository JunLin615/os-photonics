"""Two-winding Green expansion reuse. #1110 comment 8233264845."""
import numpy as np
from os_photonics.green_jones import basis, reweight

rotation = np.exp(1j*np.deg2rad(21))


def harmonic(c):
    return lambda r, u: .003*c*(2*r-1)*(r*np.sqrt(1-u*u))**3


def generate(i, beta):
    harmonics = {3: harmonic(rotation**3), -3: harmonic(beta*rotation.conjugate()**3)}
    return basis(radius_nm=142.08, core=1.5+.01j, wavelength_nm=532, irradiance_W_m2=1000,
                 harmonics=harmonics, order=10+2*i, degrees=2, radial=24+4*i, polar=22+4*i)


for i in (0, 1):
    base = generate(i, 1)
    for beta in (0, .01, .1, 1, 1j, -.2+.3j):
        actual = reweight(channels=base, weights={-3: beta, 3: 1})
        direct = generate(i, beta)
        errors = np.max([np.linalg.norm(actual[key]["terms_nm"]-direct[key]["terms_nm"],
                                        axis=(1, 2)) for key in base], axis=0)
        print(10+2*i, beta, errors)
        assert np.all(errors <= 1e-10)

for bad in ({3: 1}, {1: 2, -3: 1}, {3: 1, -3: np.inf}):
    with np.testing.assert_raises(ValueError):
        reweight(channels=base, weights=bad)
