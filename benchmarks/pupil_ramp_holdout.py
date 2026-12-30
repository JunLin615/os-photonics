"""Conditional left-ramp inference with held right windows. #7 8233087203."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from os_photonics.pupil_moment_channel import _pooled, design
from os_photonics.ramp_edge import correct
from os_photonics.ramp_shape import _compose, ramps, infer
from pupil_channel_knot import response


def study(raw, stream):
    plan = design(**raw["model"])
    p = _compose(list(map(F, plan["coefficients"][0])), F(21, 64), F(1, 64))
    q = np.convolve([F(0)]*3+[F(20)], np.convolve([1, -3, 3, -1], [F(8, 9), -4, 4]))

    @lru_cache(None)
    def windows(s):
        return list(response(plan, raw["powers"], s))

    aligned = windows(F(1, 3))
    mass = sum(m for _, _, m in aligned)
    delta = sum(d*m for _, d, m in aligned)

    def fit(split, sample, truth, actual):
        base, change = ramps(p, split), ramps(q, split)
        for error in ("0", ".000001", ".00001", ".0001"):
            row = infer(base=base, change=change, left=sample[:2], amplitude=(-2, 2), residual=error)
            if row is None:
                yield dict(error=error, status="empty")
                continue
            a, b = row["amplitude"]
            pad = mass*F(error)
            low, high = sorted((delta*a, delta*b))
            low, high = low-pad, high+pad
            right = row["right"]
            yield dict(error=error, status="bounded", amplitude=list(map(str, (a, b))),
                       shift=list(map(str, (low, high))), right=[list(map(str, r)) for r in right],
                       amplitude_covered=a <= truth <= b, shift_covered=low <= truth*delta <= high,
                       excludes_zero=not low <= 0 <= high,
                       right_covered=[l <= x <= h for (l, h), x in zip(right, actual[2:])],
                       intersects=[l <= y and x <= h for (l, h), (x, y) in zip(right, sample[2:])])

    for i, event in enumerate(map(json.loads, stream)):
        cal = event["joint"]
        sample = []
        for frame in event["frames"][:4]:
            _, interval = _pooled([frame], raw["risk"]/6, F(1), F(1), maximum_count=2*10**12)
            sample.append(correct(interval=interval, gain=cal["gain"]))
        s = F(1, 3)+F(event["offset"])
        t = event["truth"]
        actual = [b+t*d for b, d, _ in windows(s)]
        for report in fit(cal["split"], sample, t, actual):
            yield dict(index=i, truth=t, budget=event["budget"], drift=event["drift"], **report)

    for s, t in product((F(1, 3), F(7, 20)), (0, 1)):
        actual = [b+t*d for b, d, _ in windows(s)]
        u = (F(1, 2)-s)/(1-s)
        actual[2] += (1-u)**2/1000
        actual[3] += (1-u*u)/1000
        for report in fit((s, s), [(x, x) for x in actual], t, actual):
            # The injected step changes the integral, so omit model-only flags.
            for key in ("shift_covered", "excludes_zero"):
                report.pop(key, None)
            yield dict(shifted=str(s), truth=t, **report)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for row in study(json.loads(path.read_text())["calibration"], sys.stdin):
        print(json.dumps(row, allow_nan=False))
