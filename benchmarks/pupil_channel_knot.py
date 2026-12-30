"""Local ramp standards split at the source knot. #7 comment 8232060030."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np
from os_photonics.pupil_moment_channel import _pooled, design
from os_photonics.sector_pupil import _interval
from pupil_channel_ramps import hidden


def response(plan, powers, split):
    # x=(21+t)/64 in the affected state. Integrate polynomials in t.
    original = list(map(F, plan["coefficients"][0]))
    q = [F(0)]
    for c in reversed(original):
        q = np.convolve(q, [F(21, 64), F(1, 64)])
        q[0] += c
    bump = np.convolve([F(0)]*3+[F(20)], np.convolve([1, -3, 3, -1], [F(8, 9), -4, 4]))

    density = [F(p)*d for p, d in zip(powers[0], (3, F(3, 2), F(3, 2), 3))]

    def source(t):
        x = (21+t)/64
        j = 1 if x <= F(1, 3) else 2
        return density[j]+(density[j+1]-density[j])*(3*x+3-2*j)/2

    edges = [F(0), F(1)] if not split else [F(0), split, F(1)]
    z, w = np.polynomial.legendre.leggauss(16)
    for a, b in zip(edges, edges[1:]):
        for endpoint in (a, b):
            # Normalized affine density on the subwindow, peaking at endpoint.
            opposite = a+b-endpoint
            scale = 2/((endpoint-opposite)*(b-a))
            def integral(p):
                c = np.convolve(p, [-opposite*scale, scale])
                exact = sum(v*(b**i-a**i)/i for i, v in enumerate(c, 1))
                t = float(a)+float(b-a)*(z+1)/2
                # Evaluate the original factored function to avoid cancellation
                # in the expanded eighth-degree polynomial at the right edge.
                if p is bump:
                    values = 20*t**3*(1-t)**3*((2*t-1)**2-1/9)
                else:
                    values = np.polynomial.polynomial.polyval((21+t)/64, list(map(float, original)))
                check = w@(values*(1-z if endpoint == a else 1+z))/2
                if abs(float(exact)-check) > 1e-13:
                    raise ArithmeticError("quadrature mismatch")
                return exact

            mass = source(endpoint)*(b-a)/128 if split == F(1, 3) else None
            yield integral(q), integral(bump), mass


def trial(raw):
    plan = design(**raw["model"])
    expected = hidden(plan, raw["powers"])
    rng = np.random.default_rng(615103)
    g, h = _interval(raw["gain"])
    for split in (0, F(1, 3), F(1, 2), F(2, 3)):
        windows = list(response(plan, raw["powers"], split))
        if not split:
            assert all(d == 0 for _, d, _ in windows)
        matched = split == F(1, 3)
        if matched:
            change = sum(d*m for _, d, m in windows)
            assert abs(float(change)-expected) < 1e-17
        for budget, truth, repeat in product((10**6, 10**8, 10**10, 10**12), (0, 1), range(16)):
            level = budget/len(windows)
            covered, detected = True, False
            shifts = [F(0), F(0)]
            frames = []
            for i, (base, delta, mass) in enumerate(windows):
                value = base+truth*delta
                y = float(value)
                a, b, u, v = map(int, rng.poisson([level*(1+y)/2+300, level*(1-y)/2+500, 3000, 5000]))
                frame = dict(id=f"b{i}", T=a, C=b, dark=dict(id=f"d{i}", T=u, C=v, duration_ratio=10))
                _, limits = _pooled([frame], raw["risk"]/len(windows), g, h, maximum_count=2*10**12)
                if limits is None:
                    raise ArithmeticError("count mismatch")
                lo, hi = limits
                covered &= lo <= value <= hi
                detected |= not lo <= base <= hi
                if matched:
                    shifts = [x+mass*(bound-base) for x, bound in zip(shifts, limits)]
                frames.append(dict(raw=frame, nominal=float(base), delta=float(delta),
                                   limits=list(map(str, limits))))
            yield dict(split=str(split), budget=budget, truth=truth, repeat=repeat, frames=frames,
                       covered=covered, detected=detected, hidden_shift=expected,
                       shift_interval=list(map(str, shifts)) if matched else None,
                       excludes_zero=not shifts[0] <= 0 <= shifts[1] if matched else None)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    for result in trial(json.loads(path.read_text())["calibration"]):
        print(json.dumps(result, allow_nan=False))
