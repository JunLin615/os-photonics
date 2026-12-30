"""Continuous checks on 34 negative-bias frames. #1110 comment 8233659617."""
from fractions import Fraction
from math import nextafter, inf, log
import json
import sys
import numpy as np
from scipy.optimize import linprog
from flint import arb, ctx
from os_photonics.count_limits import _mean_interval
from os_photonics.line_monitor import prepare
from os_photonics.line_certificate import sample, lower


def tightened(row):
    frame = row["frame"]
    limits = {}
    for key, name in zip(("linear", "quadratic", "cubic"), ("normalized_mean", "second", "third")):
        arm = frame[key]
        intervals = []
        threshold = log(24/frame["alpha"])
        e = Fraction(arm["efficiency_error"])
        for n, dark, gain in zip(arm["counts"], arm["dark_counts"], (arm["red_gain"], (1, 1))):
            a, b = map(Fraction, _mean_interval(n, threshold))
            c, d = map(Fraction, _mean_interval(dark, threshold))
            g, h = map(Fraction, gain)
            lo = (a-d/arm["dark_duration_ratio"])/(row["n"]*h*(1+e))
            hi = (b-c/arm["dark_duration_ratio"])/(row["n"]*g*(1-e))
            intervals.append((lo, hi))
        (a, b), (c, d) = intervals
        gap = Fraction(arm["split_error"])
        lo, hi = max(a, 1-d, 0)-gap, min(b, 1-c, 1)+gap
        if name != "second":
            lo, hi = 2*lo-1, 2*hi-1
        x, y = row["result"]["limits"][name]
        limits[name] = [max(x, nextafter(float(lo), -inf)), min(y, nextafter(float(hi), inf))]
    assert all(limits[k][0] <= Fraction(m) <= limits[k][1] for k, m in zip(limits, row["moments"]))
    return limits


def propose(grid, limits, direction):
    t = np.array(list(map(float, grid["points"])))
    y = np.array([float((v*direction).lower()) for v in grid["values_N"]])*1e25
    cols = t[:, None]**np.arange(1, 4)
    lo, hi = np.array([limits[k] for k in ("normalized_mean", "second", "third")]).T
    sol = linprog(-np.r_[1., lo, -hi], A_ub=np.column_stack((np.ones(len(t)), cols, -cols)),
                  b_ub=y, bounds=[(None, None)]+[(0, None)]*6)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return [str(float(v*1e-25)) for v in sol.x[1:4]-sol.x[4:]]


def compare(stream):
    bases, grids, unknown = {}, {}, {}
    for row in map(json.loads, stream):
        identity = tuple(row[k] for k in ("pair", "dispersion", "bias", "s", "draw", "error"))
        if row["mode"] == "unknown":
            unknown[identity] = row["shared"]
        if row["mode"] != "exact" or row["reversal"]:
            continue
        key = row["pair"], row["dispersion"]
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        assert row["bias"] == "-.05"
        for mode, limits in (("box", row["result"]["limits"]), ("known", tightened(row))):
            for bias in (["-.05"]*2, ["-.051", "-.049"]):
                for n in (128, 512):
                    checks = []
                    for i, direction in enumerate(row["target_signs"]):
                        cache = key, i, tuple(bias), n
                        if cache not in grids:
                            grids[cache] = sample(model=bases[key][i], mixing=".25",
                                                  bias_range=bias, segments=n)
                        grid = grids[cache]
                        slopes = propose(grid, limits, direction)
                        bound = lower(grid=grid, limits=limits, direction=direction, slopes_N=slopes)
                        assert bound <= arb(row["target_N"][i])*direction
                        controls = row["trials"]+unknown[identity] if mode == "box" else row["shared"]
                        for trial in controls:
                            assert bound <= arb(trial["force_N"][i])*direction
                        checks.append(dict(lower_N=str(bound), sign=direction, slopes_N=slopes,
                                           passed=bool(bound > arb("1e-28"))))
                    yield dict(pair=row["pair"], dispersion=row["dispersion"], s=row["s"],
                               draw=row["draw"], error=row["error"], mode=mode, bias=bias, grid=n,
                               setup=row["setup"], frame=row["frame"], limits=limits, checks=checks,
                               passed=all(c["passed"] for c in checks))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare(sys.stdin):
            print(json.dumps(row), flush=True)
