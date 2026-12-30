"""Synthetic two-line mixtures, fixed design. #1110 comment 8231302954."""
from itertools import product
import json
import numpy as np
from os_photonics.spectral_centroid import infer


def rows():
    rng = np.random.default_rng(61519)
    profiles = [([-1, 1], [.5, .5]), ([-1, 1], [.49, .51]), ([-.6, .2], [.25, .75])]
    dark = np.array([23., 31.])
    for half, n, (x, power) in product((.001, .01, .05), (10**4, 10**6, 10**9), profiles):
        mean = float(round(np.dot(x, power), 12))
        fractions = np.array([1+mean, 1-mean])/2
        # Reuse the identical raw frames for the two calibration budgets.
        for draw in range(16):
            counts = rng.poisson(dark+n*fractions).tolist()
            blank = rng.poisson(10*dark).tolist()
            for e in (0., .001):
                case = dict(kind="synthetic", source="complementary power channels",
                            center_nm=532, half_nm=half, counts=counts, dark_counts=blank,
                            dark_duration_ratio=10, efficiency_error=e, red_gain=[1-e, 1+e],
                            split_error=e/10, alpha=.005, stationary=True, stable_dark=True,
                            linear_poisson=True, unsaturated=True, power_response=True)
                out = infer(**case)
                a, b = out["normalized"]
                yield dict(lines=x, weights=power, draw=draw, photons=n, query=case,
                           result=out, covered=a <= mean <= b, passed=out["half_bound_nm"] <= .0002)


if __name__ == "__main__":
    for row in rows():
        print(json.dumps(row, allow_nan=False))
