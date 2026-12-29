"""Conditional analyzer passband design from exported dual bounds."""
from itertools import combinations
import json
import math
import sys


def plan(windows, max_bands, *, center=None, error=None, min_nm=0., min_weight=0., counts=None):
    """Maximize a lower bound for each exact number of contiguous windows."""
    n = len(windows)
    if counts is not None:
        if (center is not None or error is not None or
                not isinstance(counts.get("source"), str) or not counts["source"].strip() or
                counts.get("profile_matched") is not True or counts.get("fixed_exposure") is not True or
                counts.get("model") != "ideal_split_poisson" or not 1e-12 <= counts["alpha"] < 1):
            raise ValueError("need a calibrated fixed exposure instead of assumed split bounds")
        if len(counts["bins"]) != n:
            raise ValueError("one count pair per exported interval")
        for row, cell in zip(counts["bins"], windows):
            if (row["range_nm"] != cell["range_nm"] or row.get("saturated") is not False or
                    any(type(row[k]) is not int or not 0 <= row[k] <= 10**12 for k in ("p_e", "s_e"))):
                raise ValueError("invalid count or spectral registration")
    center = .5 if center is None else center
    error = .05 if error is None else error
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
    slopes = [k/16-1 for k in range(33)]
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
        costs.append([w*l for m, l, _ in col])

    # One common multiplier per prospective analyzer band.
    score, bounds = {}, {}
    for i in range(n):
        acc = [0.]*33
        weight = 0.
        p = s = 0
        for j in range(i+1, n+1):
            weight += weights[j-1]
            acc = [x+y for x, y in zip(acc, costs[j-1])]
            if counts is not None:
                r = counts["bins"][j-1]
                p += r["p_e"]
                s += r["s_e"]
                if p+s:
                    # Simultaneous even when the final cuts depend on counts.
                    width = math.sqrt(math.log(n*(n+1)/counts["alpha"])/(2*(p+s)))
                    f, g = max(0., p/(p+s)-width), min(1., p/(p+s)+width)
                else:
                    f, g = 0., 1.
            if edges[j]-edges[i] >= min_nm and weight >= min_weight:
                bounds[i, j] = [f, g]
                score[i, j] = max(0., max(z+weight*min(m*f, m*g)
                                         for z, m in zip(acc, slopes)))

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
            idx = [0]+[edges.index(x) for x in cuts]
            row = dict(bands=k, edges_nm=edges[:1]+cuts,
                       fractions=[bounds[i, j] for i, j in zip(idx, idx[1:])])
            if counts is not None:
                row.update(confidence_floor=max(0., value-1e-11), alpha=counts["alpha"],
                           source=counts["source"])
            else:
                row.update(conditional_floor=max(0., value-1e-11))
            answers.append(row)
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

    def synthetic(cells, events):
        return dict(source="synthetic rounded split means", alpha=.05,
                    model="ideal_split_poisson", profile_matched=True, fixed_exposure=True,
                    bins=[dict(range_nm=r["range_nm"], saturated=False,
                               p_e=round(events*r["weight"]/2), s_e=round(events*r["weight"]/2))
                          for r in cells])

    empty = plan(toy, 2, counts=synthetic(toy, 0))
    assert empty[0]["fractions"] == [[0., 1.]]
    expected = math.sqrt(math.log(72/.05)/16000)
    fixed = plan(toy, 1, counts=synthetic(toy, 8000))[0]
    assert fixed["fractions"] == [[.5-expected, .5+expected]]
    for field, value in (("saturated", True), ("p_e", -.5), ("range_nm", [500, 502])):
        bad = synthetic(toy, 20)
        bad["bins"][0][field] = value
        try:
            plan(toy, 2, counts=bad)
        except ValueError:
            continue
        raise AssertionError("invalid count accepted")

    for events in (1000, 100000, 10000000):
        rows = plan(windows, 8, counts=synthetic(windows, events), min_nm=10, min_weight=.01)
        best = max(rows, key=lambda r:r["confidence_floor"])
        print(json.dumps(dict(expected_events=events, best=best)))

    for error in (0., .05):
        choices = plan(windows, 8, error=error, min_nm=10, min_weight=.01)
        print(json.dumps(dict(p_half_width=error, choices=choices)))


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        model = json.load(stream)
    cell = next(c for c in model["signal_split"] if c["angles"] == [49.5, 50])
    check(cell["windows"])
