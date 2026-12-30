"""Compare free-center reconstruction with two moment matrices, #1110 comment 8236598789."""
from fractions import Fraction as F
import json
from pathlib import Path

from os_photonics.line_free import witness
from os_photonics.line_metamer import moments, spectrum


def admissible(target, h, shape):
    # Moments of Y=X-hU=(1-h)t. For each sign, require E[(a±Y)(p+qY)^2]>=0.
    _, m, v, w = target
    a = 1-h
    noise = h*h*(F(1, 3) if shape == "uniform" else F(1, 6))
    if h == 1:
        return (m, v, w) == (0, noise, 0)
    v -= noise
    w -= 3*m*noise
    for s in (-1, 1):
        x, y, z = a+s*m, a*m+s*v, a*v+s*w
        if min(x, z, x*z-y*y) < 0:
            return False
    return True


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    pair = json.loads(path.read_text())["alternatives"]
    first, second = [moments(spectrum(**s)) for s in pair["spectra"]]
    assert first == second
    for shape in ("uniform", "triangle"):
        for h in map(F, "0 .0001 .0005 .001 .002 .005 .01 .02 .05 .075 .1 .2 .5 1".split()):
            result = witness(first, h, shape)
            psd = admissible(first, h, shape)
            assert psd == (result is not None)
            centers = None if result is None else {str(t): str(p) for t, p in result.items()}
            print(json.dumps(dict(h=str(h), shape=shape, admissible=psd, centers=centers)))
