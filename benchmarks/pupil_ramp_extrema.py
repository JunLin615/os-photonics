"""Replay both saturated responses with rational trapezoids. #7 8233141701."""
from fractions import Fraction as F
import json
from pathlib import Path
from os_photonics.ramp_extrema import extrema
from pupil_channel_knot import response, design


def replay(segments, split, density, knot):
    a, b, c = density

    def source(t):
        if t <= knot:
            return a+(b-a)*t/knot
        return b+(c-b)*(t-knot)/(1-knot)

    value = F(0)
    means = [F(0)]*4
    end = F(0)
    for u, v, sign in segments:
        assert u == end and u < v and abs(sign) == 1
        end = v
        edges = [u]+sorted(t for t in {knot, split} if u < t < v)+[v]
        for left, right in zip(edges, edges[1:]):
            weight = sign*(right-left)
            value += weight*(source(left)+source(right))/128
            i, low, high = (0, 0, split) if right <= split else (2, split, 1)
            means[i] += weight*(2*high-left-right)/(high-low)**2
            means[i+1] += weight*(left+right-2*low)/(high-low)**2
    assert end == 1
    return value, means


def trial(raw):
    plan = design(**raw["model"])
    powers = raw["powers"]
    knot = F(1, 3)
    aligned = list(response(plan, powers, knot))
    nominal, delta = [sum(r[j]*r[2] for r in aligned) for j in (0, 1)]
    p = [F(v)*w for v, w in zip(powers[0], (3, F(3, 2), F(3, 2), 3))]
    density = (p[2]+(p[1]-p[2])/128, p[2], p[2]+(p[3]-p[2])/64)
    offsets = [F(0)]+[sign*F(x) for x in (".001", ".01", ".02", ".04", ".05", "1/60")
                      for sign in (-1, 1)]
    for offset in offsets:
        split = knot+offset
        windows = list(response(plan, powers, split))
        for truth in (0, 1):
            means = [base+truth*change for base, change, _ in windows]
            result = extrema(means=means, split=split, density=density, knot=knot, width=F(1, 64))
            for row in result.values():
                assert replay(row["segments"], split, density, knot) == (row["value"], means)
            lo, hi = [result[key]["value"]-nominal for key in ("lower", "upper")]
            assert lo <= truth*delta <= hi
            yield dict(offset=offset, truth=truth, means=means, result=result, target=truth*delta,
                       shift=[lo, hi], excludes_zero=not lo <= 0 <= hi, opposite=lo < 0 < hi)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for row in trial(json.loads(path.read_text())["calibration"]):
        print(json.dumps(row, default=str, allow_nan=False))
