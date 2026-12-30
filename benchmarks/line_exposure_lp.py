"""Cross-check fixed exposure alternatives via an independent linear program."""
import json
import sys
from fractions import Fraction
from math import log
from scipy.optimize import linprog
from os_photonics.count_limits import _mean_interval


def feasible(channels):
    # Free common scale and one actual red nominal count per channel.
    matrix, rhs = [], []
    for i, (a, b, c, d, lo, hi) in enumerate(channels):
        for z, r, limit in ((0, 1, b), (0, -1, -a), (1, -1, d), (-1, 1, -c),
                            (-hi, 1, 0), (lo, -1, 0)):
            matrix.append([z]+[r if j == i else 0 for j in range(len(channels))])
            rhs.append(limit)
    out = linprog([1]+[0]*len(channels), A_ub=matrix, b_ub=rhs)
    if out.status not in (0, 2):
        raise ArithmeticError(out.message)
    return out.success


def compare(row):
    threshold = log(24/row["frame"]["alpha"])
    for trial in row.get("trials", []):
        p = list(map(float, trial["masses"]))
        t = [float(Fraction(v)) for v in trial["positions"]]
        m, v, w = [sum(a*b**j for a, b in zip(p, t))/sum(p) for j in (1, 2, 3)]
        constraints = []
        for k, f in zip(("linear", "quadratic", "cubic"), ((1+m)/2, v, (1+w)/2)):
            channel = row["frame"][k]
            g, h = channel["red_gain"]
            e = channel["efficiency_error"]
            limits = []
            for n, d in zip(channel["counts"], channel["dark_counts"]):
                a, b = _mean_interval(n, threshold)
                x, y = _mean_interval(d, threshold)
                duration = channel["dark_duration_ratio"]
                limits.append((a-y/duration, b-x/duration))
            (a, b), (x, y) = limits
            constraints.append((a/(h*(1+e)), b/(g*(1-e)), x/(1+e), y/(1-e),
                                f-channel["split_error"], f+channel["split_error"]))
        yield dict(joint=feasible(constraints), separate=all(feasible([c]) for c in constraints))


if __name__ == "__main__":
    for row in map(json.loads, sys.stdin):
        for result in compare(row):
            print(json.dumps(result))
