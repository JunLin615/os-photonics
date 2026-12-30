"""Second-order collision of ±3 and zero. #1110 comment 8234110420."""
from itertools import product
import numpy as np
from os_photonics.green_jones import basis, radial_pair_basis, radial_pair_weights


def profiles(beta=1, offset=1):
    def term(j, gain):
        rot = gain*np.exp(1j*j*np.deg2rad(21))
        return lambda r, u: .003*rot*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)

    return {3: term(3, 1), -3: term(-3, beta), 0: term(0, offset)}


for (r, w), i in product(((142.08, 532), (161, 488)), (0, 1)):
    settings = dict(radius_nm=r, wavelength_nm=w, order=10+2*i, core=1.5+.01j,
                    irradiance_W_m2=1000, radial=24+4*i, polar=22+4*i)
    saved = radial_pair_basis(harmonics=profiles(), **settings)
    for beta, offset in product((1j, -.2+.3j), (.5, -.25+.25j)):
        actual = radial_pair_weights(expansion=saved, weights={3: 1, -3: beta, 0: offset})
        direct = basis(**settings, degrees=2, harmonics=profiles(beta, offset))
        errors = np.max([np.linalg.norm(actual[key]["terms_nm"]-direct[key]["terms_nm"],
                                        axis=(1, 2)) for key in direct], axis=0)
        print(r, w, i, beta, offset, errors)
        assert np.all(errors <= 1e-10)

for bad in ({3: 1}, {0: 1, -3: 1, 4: 1}, {3: 1, -3: np.inf, 0: 1}):
    with np.testing.assert_raises(ValueError):
        radial_pair_weights(expansion=saved, weights=bad)
