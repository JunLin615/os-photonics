"""Conditional analyzer passband design from exported dual bounds."""
from itertools import combinations
import json
import math
import sys


def plan(windows, max_bands, *, center=.5, error=.05, min_nm=0., min_weight=0.):
    """Maximize a lower bound for each exact number of contiguous windows."""
    n = len(windows)
    if not (1 <= n <= 256 and type(max_bands) is int and 1 <= max_bands <= n and
            0 <= center <= 1 and 0 <= error <= 1 and 0 <= min_weight <= 1 and
            math.isfinite(min_nm) and min_nm >= 0):
        raise ValueError("invalid plan")
    f, g = max(0., center-error), min(1., center+error)
    weights = [r["weight"] for r in windows]
    if abs(math.fsum(weights)-1) > 1e-10:
        raise ValueError("need the complete measure")
    edges = [windows[0]["range_nm"][0]]
    costs = []
    for row in windows:
        a, b = row["range_nm"]
        w = row["weight"]
        if not edges[-1] == a or not 0 < a < b < math.inf or not 0 < w <= 1:
            raise ValueError("need positive contiguous windows")
        edges.append(b)
        col = row["split_support"]
        if len(col) != 33 or any(m != i/16-1 or not -1.01 <= l <= h <= 2.01
                                 for i, (m, l, h) in enumerate(col)):
            raise ValueError("unexpected multiplier grid")
        costs.append([w*(l+min(m*f, m*g)) for m, l, _ in col])

    # One common multiplier per prospective analyzer band.
    score = {}
    for i in range(n):
        acc = [0.]*33
        weight = 0.
        for j in range(i+1, n+1):
            weight += weights[j-1]
            acc = [x+y for x, y in zip(acc, costs[j-1])]
            if edges[j]-edges[i] >= min_nm and weight >= min_weight:
                score[i, j] = max(0., max(acc))

    previous = {0: (0., [])}
    answers = []
    for k in range(1, max_bands+1):
        current = {}
        for j in range(k, n+1):
            for i, (value, cuts) in previous.items():
                if (i, j) not in score:
                    continue
                candidate = value+score[i, j]
                if j not in current or candidate > current[j][0]:
                    current[j] = candidate, cuts+[edges[j]]
        if n in current:
            value, cuts = current[n]
            answers.append(dict(bands=k, edges_nm=edges[:1]+cuts,
                                conditional_floor=max(0., value-1e-11)))
        previous = current
    return answers


def check(windows):
    # Enumerate all one- and two-cut designs on a small independent
    # piecewise constant spectrum using direct half-mass sorting.
    gaps = [x/16 for x in (2, 3, 10, -6, -2, -3, 11, 13)]
    toy = [dict(weight=1/8, range_nm=[500+i, 501+i],
                split_support=[[m, min(.5-d/2, .5+d/2-m), max(.5-d/2, .5+d/2-m)]
                               for m in (k/16-1 for k in range(33))])
           for i, d in enumerate(gaps)]
    def direct(i, j):
        ordered = sorted(gaps[i:j])
        half = len(ordered)/2
        return sum(.5-d/2+d*min(1., max(0., half-r))
                   for r, d in enumerate(ordered))/8

    for result in plan(toy, 3, error=0):
        best = max(sum(direct(i, j) for i, j in zip((0,)+cuts, cuts+(8,)))
                   for cuts in combinations(range(1, 8), result["bands"]-1))
        assert abs(best-result["conditional_floor"]) < 2e-11
    assert len(plan(toy, 3, min_nm=3)) == 2
    assert not plan(toy, 2, min_nm=9)

    for error in (0., .05):
        choices = plan(windows, 8, error=error, min_nm=10, min_weight=.01)
        print(json.dumps(dict(p_half_width=error, choices=choices)))


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        model = json.load(stream)
    cell = next(c for c in model["signal_split"] if c["angles"] == [49.5, 50])
    check(cell["windows"])
