"""Identical light and dark laws on the saved fourth-monitor pairs, #1110 comment 8236773712."""
from fractions import Fraction as F
import json
import sys

from scipy.optimize import linprog
from os_photonics.split_law import compare


def feasible(pair, n, e, d):
    # Variables are two red doses and two common arm means.
    matrix, rhs = [], []
    for i in (0, 1):
        for j, dark in enumerate((20, 30)):
            for sign in (-1, 1):
                slope = (1+sign*e)**(2-j)
                row = [0.]*4
                row[i] = sign*slope*(2*j-1)
                row[2+j] = sign
                matrix.append(row)
                rhs.append(sign*(slope*n*j+max(0, dark+sign*d)))
    bounds = [(n*max(0, float(x)-.0001), n*min(1, float(x)+.0001)) for x in pair]
    lp = linprog([0.]*4, A_ub=matrix, b_ub=rhs, bounds=bounds+[(0, None)]*2)
    assert lp.status in (0, 2)
    return lp.success


def study(stream):
    seen = set()
    for row in map(json.loads, stream):
        if row["nominal"] != 10**6 or row["truth"] != 0:
            continue
        case = {k: row[k] for k in ("h", "g", "ramp", "positive", "negative")}
        key = tuple(case.values())
        assert key not in seen
        seen.add(key)
        pair = list(map(F, row["red"]))
        for n in (10**6, 10**8):
            for ppm in (0, 1000, 10000):
                e = F(ppm, 10**6)
                for d in (0, 20, 200, 2000, 20000):
                    result = compare(red_pair=pair, nominal_counts=n, relative_error=e, split_error=".0001",
                                     dark_means=(20, 30), dark_change=d)
                    lp = feasible(pair, n, float(e), d)
                    yield dict(case, red=row["red"], nominal=n, ppm=ppm, drift=d,
                               lp_equal=lp, matched=lp == result["equal"], **result)
    assert len(seen) == 100


if __name__ == "__main__":
    for row in study(sys.stdin):
        print(json.dumps(row))
