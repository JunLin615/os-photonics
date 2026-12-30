"""Verify continuous split brackets against direct moment extremizers. #7 8233182981."""
from fractions import Fraction as F
import json
from pathlib import Path
import numpy as np
from os_photonics.ramp_threshold import threshold
from os_photonics.ramp_shape import _compose
from os_photonics.ramp_extrema import extrema
from pupil_ramp_extrema import design, response, replay, trial


def check(raw):
    plan = design(**raw["model"])
    base = _compose(list(map(F, plan["coefficients"][0])), F(21, 64), F(1, 64))
    bump = np.convolve([F(0)]*3+[F(20)], np.convolve([1, -3, 3, -1], [F(8, 9), -4, 4]))
    poly = np.polynomial.polynomial.polyadd(base, bump)
    powers = raw["powers"]
    knot = F(1, 3)
    aligned = list(response(plan, powers, knot))
    nominal, delta = [sum(r[j]*r[2] for r in aligned) for j in (0, 1)]
    p = [F(v)*w for v, w in zip(powers[0], (3, F(3, 2), F(3, 2), 3))]
    density = (p[2]+(p[1]-p[2])/128, p[2], p[2]+(p[3]-p[2])/64)
    samples = [r for r in trial(raw) if r["truth"]]
    for sign in (-1, 1):
        result = threshold(polynomial=poly, density=density, knot=knot, width=F(1, 64),
                           change=delta, direction=sign, maximum=".05", tolerance="1e-10")
        if result["status"] == "bracketed":
            for d, limit in zip(result["distance"], result["upper"]):
                split = knot+sign*d
                means = [b+c for b, c, _ in response(plan, powers, split)]
                row = extrema(means=means, split=split, density=density, knot=knot, width=F(1, 64))
                assert replay(row["upper"]["segments"], split, density, knot) == (nominal+limit, means)
            lo, hi = result["distance"]
            for sample in samples:
                d = sign*sample["offset"]
                if d >= 0:
                    assert d <= lo or d >= hi
                    assert sample["excludes_zero"] == (d <= lo)
            result["bracket"] = list(map(float, (lo, hi)))
        yield dict(direction=sign, **result)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for row in check(json.loads(path.read_text())["calibration"]):
        print(json.dumps(row, default=str, allow_nan=False))
