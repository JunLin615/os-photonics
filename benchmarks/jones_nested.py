"""Four-channel nested Green comparison. #1110 comment 8234542759."""
from itertools import product
import json
import numpy as np
from os_photonics.green_jones import basis, nested_basis, nested_weights


def profile(j, gain):
    coefficient = .001*gain*np.exp(1j*j*np.deg2rad(21))
    return lambda r, u: coefficient*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)


def compare(active, radius, wavelength, i):
    settings = dict(radius_nm=radius, wavelength_nm=wavelength, core=1.5+.01j,
                    order=13+2*i, polar=22+4*i, radial=24+4*i, irradiance_W_m2=1000)
    saved = nested_basis(harmonics={j: profile(j, 1) for j in active}, **settings)
    for name, weights in (("unit", {j: 1 for j in active}),
                          ("phase", {j: np.exp(1j*j*j/7) for j in active}),
                          ("mixed", {j: .4j if j < 0 else .6 for j in active})):
        pred = nested_weights(expansion=saved, weights=weights)
        direct = basis(harmonics={j: profile(j, v) for j, v in weights.items()},
                       degrees=2, **settings)
        for key in direct:
            errors = np.linalg.norm(pred[key]["terms_nm"]-direct[key]["terms_nm"], axis=(1, 2))
            yield dict(radius_nm=radius, wavelength_nm=wavelength, order=settings["order"],
                       profile=name, windings=active, spin=key[0], counter=key[1],
                       residual_nm=errors.tolist(), passed=bool(np.all(errors <= 1e-10)))


if __name__ == "__main__":
    for modes, geometry, i in product(([-6, -3, 0, 3, 6], [-5, -3, 0, 2]),
                                      ((142.08, 532), (161, 488)), (0, 1)):
        for row in compare(modes, *geometry, i):
            print(json.dumps(row, allow_nan=False), flush=True)
