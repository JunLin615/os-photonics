"""Exact whole-core tilted-window ambiguity. #7 8233884005."""
from fractions import Fraction as F
from bisect import bisect_right
import json
from pathlib import Path
from os_photonics.pupil_moment_channel import design
from os_photonics.ramp_partition import integrate
from os_photonics.ramp_shape import _compose


def replay(edges, knots, p, means, row):
    values = [[F(0), F(0)] for _ in means]
    end = edges[0]
    total = F(0)
    for x, y, sign in row["segments"]:
        assert x == end and x < y and abs(sign) == 1
        end = y
        i = bisect_right(edges, x)-1
        a, b = edges[i:i+2]
        assert y <= b
        values[i][0] += sign*(y-x)*(2*b-x-y)/(b-a)**2
        values[i][1] += sign*(y-x)*(x+y-2*a)/(b-a)**2
        for l, h, v, w in zip(knots, knots[1:], p, p[1:]):
            left, right = max(x, l), min(y, h)
            if right > left:
                mid = (left+right)/2
                total += sign*(right-left)*(v+(w-v)*(mid-l)/(h-l))
    assert end == edges[-1] and values == means and total == row["value"]


def run(raw, n):
    model = raw["model"]
    plan = design(**model)
    knots = list(map(F, raw["knots"]))
    edges = [F(2*i, n)-1 for i in range(n+1)]
    nominal = F(plan["nominal_contrast"])
    sums = dict(lower=F(0), upper=F(0))
    states = []
    for coeff, powers in zip(plan["coefficients"], raw["powers"]):
        p = [F(x)*d for x, d in zip(powers, (3, F(3, 2), F(3, 2), 3))]
        means = []
        for lo, hi in zip(edges, edges[1:]):
            q = _compose(list(map(F, coeff)), lo, hi-lo)
            first = sum(c/(i+2) for i, c in enumerate(q))
            means.append([2*(sum(c/(i+1) for i, c in enumerate(q))-first), 2*first])
        out = integrate(edges=edges, knots=knots, density=p, means=means)
        for key in sums:
            replay(edges, knots, p, means, out[key])
            sums[key] += out[key]["value"]
        states.append(out)
    assert sums["lower"] <= nominal <= sums["upper"]
    result = {}
    for key in sums:
        shift = sums[key]-nominal
        low, high = map(F, model["nominal_W"])
        change = F(plan["scale_W"])*shift
        slack = F(model["residual_W"])
        result[key] = dict(shift=float(shift), inferred_W=[float(low-slack+change), float(high+slack+change)],
                           negative=high+slack+change < 0)
    return dict(n=n, **result, states=states)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    raw = json.loads(path.read_text())["calibration"]
    for n in (8, 16, 32, 64, 128, 12, 24, 20, 40):
        print(json.dumps(run(raw, n), default=str, allow_nan=False))
