"""Shared gain with independent split and balance standards. #7 8233025999."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np
from os_photonics.pupil_moment_channel import _pooled, design
from os_photonics.ramp_edge import bound, correct, calibrate
from pupil_channel_knot import response


def trial(raw):
    plan = design(**raw["model"])
    powers = raw["powers"]
    knot, width = F(1, 3), F(1, 20)
    aligned = list(response(plan, powers, knot))
    nominal, delta = [sum(r[j]*r[2] for r in aligned) for j in (0, 1)]
    p = [F(v)*w for v, w in zip(powers[0], (3, F(3, 2), F(3, 2), 3))]
    density = (p[2]+(p[1]-p[2])/128, p[2], p[2]+(p[3]-p[2])/64)
    rng = np.random.default_rng(615111)
    prior = dict(gain=(".997", "1.003"), split=(knot-width, knot+width))
    for off in (F("-.04"), F(0), F(".04"), width/3):
        split = knot+off
        windows = list(response(plan, powers, split))
        for gain, drift, budget, truth, repeat in product(
                (F(".998"), F("1.002")), (F(0), F(".001")), (10**8, 10**10, 10**12), (0, 1), range(4)):
            contrasts = [b+truth*c for b, c, _ in windows]+[F(0), 4*(split+drift)/3-1]
            frames, intervals = [], []
            for j, y in enumerate(contrasts):
                means = [budget*gain*(1+y)/12+300, budget*(1-y)/12+500, 3000, 5000]
                a, b, u, v = map(int, rng.poisson(list(map(float, means))))
                frame = dict(id=f"b{j}", T=a, C=b, dark=dict(id=f"d{j}", T=u, C=v, duration_ratio=10))
                _, limits = _pooled([frame], raw["risk"]/6, F(1), F(1), maximum_count=2*10**12)
                frames.append(frame)
                intervals.append(limits)

            def check(balance, edge, error):
                if None in intervals[:4+balance+edge]:
                    return dict(status="inconsistent")
                cal = calibrate(**prior, balanced=intervals[4] if balance else None,
                                rising=intervals[5] if edge else None, mismatch=error)
                if cal is None:
                    return dict(status="inconsistent")
                means = [correct(interval=i, gain=cal["gain"]) for i in intervals[:4]]
                lo, hi = bound(density=density, knot=knot, half_width=width, intervals=means,
                               width=F(1, 64), split_range=cal["split"])
                return dict(status="bounded", gain=list(map(str, cal["gain"])),
                            split=list(map(str, cal["split"])), shift=list(map(str, [lo-nominal, hi-nominal])),
                            covered=lo <= nominal+truth*delta <= hi,
                            excludes_zero=not lo <= nominal <= hi)

            yield dict(offset=str(off), gain=str(gain), drift=str(drift), budget=budget, truth=truth,
                       repeat=repeat, target=str(truth*delta), frames=frames, prior=check(False, False, 0),
                       balance=check(True, False, 0), joint=check(True, True, drift), exact=check(True, True, 0))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for row in trial(json.loads(path.read_text())["calibration"]):
        print(json.dumps(row, allow_nan=False))
