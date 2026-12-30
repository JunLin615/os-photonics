"""Separate film and support discretization in nonlinear pulse heating."""
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np
from os_photonics.guided_pulse_cycle import cycle

original = run_path(str(Path(__file__).with_name("guided_pulse_nonlinear.py")))


def column(n, m, exponent):
    width = np.diff((np.arange(m+1)/m)**exponent)
    resistance = np.r_[np.full(n, 101/(15*n)), 100*width]
    capacity = np.r_[np.full(n, 1.717e-9/n), 1e-6*width]
    links = (resistance[:-1]+resistance[1:])/2
    links[n-1] += 10
    incidence = np.eye(n+m)-np.eye(n+m, k=1)
    conductance = 1/np.r_[links, resistance[-1]/2]
    matrix = incidence.T @ (conductance[:, None]*incidence)
    if n == m and exponent == 1:
        for x, y in zip((matrix, capacity), original["network"](n, [1.]*6)):
            np.testing.assert_allclose(x, y, atol=0, rtol=1e-14)
    return matrix, capacity


def report(power, on):
    limits = {lag: cycle(period_ns=50000, peak_mW=power, on_ns=on, lag_ns=lag,
                         target_uK=1000, rate_per_s=20000, segments=256, bits=160)
              for lag in (1, 5)}
    grids = list(product((16, 32), (16, 32), (1,)))
    grids.extend([(32, 64, 1), (32, 128, 1)])
    grids.extend(product((32,), (32, 64, 128), (2,)))
    readings = {}
    for n, m, exponent in grids:
        try:
            row = original["trial"](power, on, n, 16, limits, "block", column(n, m, exponent))
            readings[n, m, exponent] = np.array([row["front_at_off_K"], row["front_slice_K"]])
        except ArithmeticError as exc:
            row = dict(peak_mW=power, on_ns=on, cells=n, unresolved=str(exc))
        yield dict(row, support=m, grading=exponent)
    pairs = [("film", (16, m, 1), (32, m, 1)) for m in (16, 32)]
    pairs += [("support", (n, 16, 1), (n, 32, 1)) for n in (16, 32)]
    pairs += [("support", (32, m, p), (32, 2*m, p)) for m, p in product((32, 64), (1, 2))]
    pairs += [("grading", (32, m, 1), (32, m, 2)) for m in (32, 64, 128)]
    for axis, a, b in pairs:
        row = dict(axis=axis, a=a, b=b, peak_mW=power, on_ns=on)
        if a in readings and b in readings:
            diff = readings[b]-readings[a]
            yield dict(row, front_change_K=diff[0], slice_change_K=diff[1],
                       within_10mK=(np.abs(diff) <= .01).tolist())
        else:
            yield dict(row, unresolved="missing comparison")


if __name__ == "__main__":
    for case in ((600, 10), (600, 50), (600, 100), (1000, 10), (1000, 50), (2000, 10)):
        for row in report(*case):
            print(json.dumps(row, allow_nan=False))
