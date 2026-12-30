"""Shared calibration, #1110 comment 8237756101. Input from line_triangle_red."""
from fractions import Fraction as F
from itertools import permutations
import json
import sys

from scipy.optimize import linprog
from os_photonics.shared_law import match
from os_photonics.split_law import match_gates


def lp(a, b, n, e, d):
    # Frozen schedules are strictly interior. A constant realization
    # needs a common fraction in each schedule and intersecting means.
    s = .0001
    intervals = [(max(z)-s, min(z)+s) for z in (a, b)]
    if all(l <= u for l, u in intervals):
        matrix, rhs = [], []
        for i in range(2):
            for j, dark in enumerate((20, 30)):
                for sign in (-1, 1):
                    scale = (1+sign*e)**(2-j)
                    row = [0.]*4
                    row[i] = sign*(2*j-1)*scale
                    row[2+j] = sign
                    matrix.append(row)
                    rhs.append(sign*(scale*n*j+max(0, dark+sign*d)))
        result = linprog([0.]*4, matrix, rhs, bounds=[(l*n, u*n) for l, u in intervals]+[(0, None)]*2)
        assert result.status in (0, 2)
        if result.success:
            return True
    # Otherwise keep two blue scales A,B, independent background
    # differences in counts and all six scaled red doses. Red scales
    # may be reduced to (1-e)*A, (1-e)*B with the same ratio.
    matrix, rhs, eq = [], [], []
    for i, pair in enumerate(zip(a, b)):
        red = [0., 0., 1., 0.]+[0.]*6
        blue = [n, -n, 0., 1.]+[0.]*6
        for j, p in enumerate(pair):
            k = 4+2*i+j
            red[k] = (1-2*j)*(1-e)
            blue[k] = 2*j-1
            for sign in (-1, 1):
                row = [0.]*10
                row[k], row[j] = sign, -sign*(p+sign*s)*n
                matrix.append(row)
                rhs.append(0.)
        eq.extend([red, blue])
    widths = [d+min(d, z) for z in (20, 30)]
    bounds = [(1-e, 1+e)]*2+[(-w, w) for w in widths]+[(0, None)]*6
    result = linprog([0.]*10, matrix, rhs, eq, [0.]*6, bounds=bounds)
    assert result.status in (0, 2)
    return result.success


def check(result, a, b, n, e, d):
    if not result["equal"]:
        return
    w = result["witness"]
    assert sorted(result["order"]) == [0, 1, 2]
    for i, k in enumerate(result["order"]):
        pair = list(map(F, w["fractions"][i]))
        assert all(abs(p-q) <= F(".0001") for p, q in zip(pair, (a[i], b[k])))
        for j, baseline in enumerate((20, 30)):
            means = []
            for p, arm in zip(pair, w["arms"][j]):
                gain, eff, bg = (F(arm[key]) for key in ("gain", "efficiency", "background"))
                assert abs(gain-1) <= e*(1-j) and abs(eff-1) <= e
                assert bg >= 0 and abs(bg-baseline) <= d
                means.append(n*(1-p if j else p)*gain*eff+bg)
            assert means[0] == means[1]


def study(stream):
    count = 0
    for row in map(json.loads, stream):
        if row["nominal"] != 10**6 or row["truth"] != 0:
            continue
        case = {k: row[k] for k in ("h", "g", "ramp", "positive", "negative")}
        a, b = [[F(".25")+p/2, F(".98")-p/2, F(".615")] for p in map(F, row["red"])]
        for n in (10**6, 10**8):
            for ppm in (0, 1000, 10000):
                e = F(ppm, 10**6)
                for d in (0, 20, 200, 2000):
                    settings = dict(first=a, second=b, nominal_counts=n, relative_error=e,
                                    split_error=".0001", dark_means=(20, 30), dark_change=d)
                    relaxed = match_gates(**settings)
                    results = [match(**settings, unknown_labels=z) for z in (False, True)]
                    for result in results:
                        check(result, a, b, n, e, d)
                    known, unknown = (r["equal"] for r in results)
                    assert known <= unknown <= relaxed["equal"]
                    assert known <= (F(relaxed["known_gap_counts"]) == 0)
                    orders = [lp(list(map(float, a)), perm, n, float(e), d)
                              for perm in permutations(map(float, b))]
                    assert known == orders[0] and unknown == any(orders), (case, n, ppm, d, orders)
                    count += 1
                    yield dict(case, nominal=n, ppm=ppm, drift=d, known=known, unknown=unknown,
                               relaxed=relaxed["equal"], solutions=results)
    assert count == 2400


if __name__ == "__main__":
    for row in study(sys.stdin):
        print(json.dumps(row))
