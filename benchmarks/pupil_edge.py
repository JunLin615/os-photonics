"""Shared uncertain window split. #7 comment 8232112733."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np
from os_photonics.pupil_moment_channel import _pooled, design
from os_photonics.ramp_edge import bound
from os_photonics.sector_pupil import _interval
from pupil_channel_knot import response


def trial(raw):
    plan = design(**raw["model"])
    powers = raw["powers"]
    knot = F(1, 3)
    aligned = list(response(plan, powers, knot))
    nominal, delta = [sum(r[j]*r[2] for r in aligned) for j in (0, 1)]
    p = [F(v)*w for v, w in zip(powers[0], (3, F(3, 2), F(3, 2), 3))]
    density = (p[2]+(p[1]-p[2])/128, p[2], p[2]+(p[3]-p[2])/64)
    rng = np.random.default_rng(615104)
    g, h = _interval(raw["gain"])
    for width, pos in product(("0", ".001", ".01", ".02", ".05"), (-1, 0, 1, knot)):
        split = knot+pos*F(width)
        windows = list(response(plan, powers, split))
        for budget, truth, repeat in product((10**8, 10**12), (0, 1), range(8)):
            records, intervals = [], []
            for j, (base, change, _) in enumerate(windows):
                y = float(base+truth*change)
                a, b, u, v = map(int, rng.poisson([budget*(1+y)/8+300, budget*(1-y)/8+500,
                                                   3000, 5000]))
                frame = dict(id=f"b{j}", T=a, C=b, dark=dict(id=f"d{j}", T=u, C=v, duration_ratio=10))
                _, pair = _pooled([frame], raw["risk"]/4, g, h, maximum_count=2*10**12)
                if pair is None:
                    raise ArithmeticError("count mismatch")
                records.append(frame)
                intervals.append(pair)

            def check(error, shared):
                lo, hi = bound(density=density, knot=knot, half_width=error,
                               intervals=intervals, width=F(1, 64), shared=shared)
                return dict(shift=list(map(str, [lo-nominal, hi-nominal])),
                            covered=lo <= nominal+truth*delta <= hi,
                            excludes_zero=not lo <= nominal <= hi)

            yield dict(width=width, position=str(pos), split=str(split), budget=budget,
                       truth=truth, repeat=repeat, records=records, target=str(truth*delta),
                       shared=check(width, True), separate=check(width, False),
                       fixed=check(0, True))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for row in trial(json.loads(path.read_text())["calibration"]):
        print(json.dumps(row, allow_nan=False))
