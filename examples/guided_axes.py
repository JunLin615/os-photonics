"""Generate isolated pole extrapolations without continuum response inputs."""
import json
import numpy as np
from os_photonics.guided_refine import refine_axes, refine_response
from os_photonics.guided_adjoint import guided_modulation
from guided_transverse import PEAK, build, integrate

RATIOS = (.94, .98, .995, 1.005, 1.02, 1.06)


def predictions(n, depth):
    data, pump, pattern = build(n, depth)
    result = guided_modulation(**data, mode_rank=4, frequencies_Hz=[PEAK*r for r in RATIOS])
    for row in result["rows"]:
        mode = row["mode"]
        shape = np.array(mode["front_shape_per_sqrt_kg"])
        if abs(pattern @ shape) < .95*np.linalg.norm(pattern)*np.linalg.norm(shape):
            raise ValueError("unresolved mixed transverse mode")
        d = complex(*mode["denominator_per_s2"])
        yield [(v, m, d) for v, m in zip(integrate(row, pump), integrate(mode, pump))]


def project(fine, xy, z, both):
    args = dict(fine=fine, coarse_xy=xy, coarse_z=z)
    return dict(raw=fine[0], diagonal=refine_response(coarse=both, fine=fine),
                additive=refine_axes(**args), tensor=refine_axes(**args, coarse_both=both))


def forecast():
    for n in (8, 12):
        grids = [predictions(x, z) for x, z in ((n, 16), (n//2, 16), (n, 8), (n//2, 8))]
        for r, rows in zip(RATIOS, zip(*grids)):
            yield dict(n=n, hz=PEAK*r, channels=[project(*triples) for triples in zip(*rows)])


if __name__ == "__main__":
    print(json.dumps(list(forecast()), default=lambda x: [x.real, x.imag], allow_nan=False))
