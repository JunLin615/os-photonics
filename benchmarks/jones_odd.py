"""Five angular harmonics with a polar gradient. #1110 comment 8235428533."""
import json
from os_photonics.green_jones import nested_basis, nested_weights
from jones_multipath import index, N, GAIN, profile, trial


def polar_index(p):
    return N+(index(p)-N)*(1+.75*p[..., 2])


def models(base, i):
    def harmonic(j, gradient):
        angular = profile(j, 1)
        return lambda r, u: angular(r, u)*(1+gradient*r*u)

    for name, slope in (("gradient", .75), ("even", 0)):
        saved = nested_basis(**base, harmonics={j: harmonic(j, slope) for j in GAIN},
                             order=13+2*i, radial=24+4*i, polar=22+4*i)
        yield name, nested_weights(expansion=saved, weights=GAIN)


if __name__ == "__main__":
    for r, w in ((142.08, 532), (169, 497)):
        base = dict(radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000, core=N)
        for row in trial(base, material=polar_index, candidates=models, methods=("gradient", "even")):
            print(json.dumps(dict(row, gradient=.75), allow_nan=False), flush=True)
