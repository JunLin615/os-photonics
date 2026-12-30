"""Finite observations, #1110 comment 8237815767. Read line_triangle_red JSONL."""
from fractions import Fraction as F
from itertools import permutations
import json
import sys

import numpy as np
from scipy.optimize import linprog
from os_photonics.count_decimal import interval
from os_photonics.shared_counts import fit


def check(schedule, boxes, order, n):
    # Keep the three red fractions and both normalized backgrounds.
    # Last two variables are reciprocals of relative signal scales.
    bounds = [(float(p)-.0001, float(p)+.0001) for p in schedule]
    bounds += [(0, None)]*2+[(1/1.001**j, 1/.999**j) for j in (2, 1)]
    matrix, rhs = [], []
    for j, baseline in enumerate((20, 30)):
        for sign in (-1, 1):
            row = [0.]*7
            row[3+j] = sign
            row[5+j] = -sign*(baseline+sign*20)/n
            matrix.append(row)
            rhs.append(0.)
        for i, k in enumerate(order):
            for sign, endpoint in zip((-1, 1), boxes[k][j]):
                row = [0.]*7
                row[i], row[3+j], row[5+j] = sign*(1-2*j), sign, -sign*float(endpoint)/n
                matrix.append(row)
                rhs.append(-sign*j)
    lp = linprog([0.]*7, matrix, rhs, bounds=bounds, options={"primal_feasibility_tolerance": 1e-10})
    assert lp.status in (0, 2)
    return lp.success


def verify(result, p, boxes, n):
    scale = list(map(F, result["signal_counts"]))
    bg = list(map(F, result["backgrounds"]))
    for j in range(2):
        assert n*F(".999")**(2-j) <= scale[j] <= n*F("1.001")**(2-j)
        assert abs(bg[j]-(20, 30)[j]) <= 20
    assert sorted(result["order"]) == [0, 1, 2]
    for i, k in enumerate(result["order"]):
        x = F(result["fractions"][i])
        assert abs(x-p[i]) <= F(".0001")
        for j, (lo, hi) in enumerate(boxes[k]):
            assert lo <= scale[j]*(1-x if j else x)+bg[j] <= hi


def study(stream):
    rng = np.random.default_rng(1592)
    rows = [r for r in map(json.loads, stream) if r["nominal"] == 10**6 and r["truth"] == 0]
    assert len(rows) == 100
    for idx in range(0, len(rows), 5):
        a, b = [[F(".25")+p/2, F(".98")-p/2, F(".615")] for p in map(F, rows[idx]["red"])]
        for truth, schedule in enumerate((a, b)):
            actual = [p+F(i, 10000) for p, i in zip(schedule, (1, -1, 0))]
            for n in (10**6, 10**8):
                signal = [(n*x*F(".999999")+40, n*(1-x)*F("1.001")+10) for x in actual]
                counts = rng.poisson(np.array(signal, dtype=float)).tolist()
                boxes = [[interval(k, risk=F(1, 600))["bounds"] for k in row] for row in counts]
                covered = all(lo <= z <= hi for pair, box in zip(signal, boxes)
                              for z, (lo, hi) in zip(pair, box))
                for candidate, p in enumerate((a, b)):
                    feasible = [check(p, boxes, order, n) for order in permutations(range(3))]
                    for unknown in (False, True):
                        result = fit(counts=counts, red_fractions=p, nominal_counts=n,
                                     split_error=".0001", relative_error=".001",
                                     dark_means=[20, 30], dark_change=20, alpha=".01",
                                     unknown_labels=unknown)
                        ok = result["status"] == "compatible"
                        assert ok == (any(feasible) if unknown else feasible[0])
                        if ok:
                            verify(result, p, boxes, n)
                        if covered and truth == candidate:
                            assert ok
                        yield dict(index=idx, truth=truth, candidate=candidate, n=n, unknown=unknown,
                                   counts=counts, covered=covered, **result)


if __name__ == "__main__":
    for row in study(sys.stdin):
        print(json.dumps(row))
