"""Exact monotone linear-fractional instrument transfer on the full unit interval."""
from fractions import Fraction as F
from itertools import combinations
from .paired import interval, limits


def _det(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))


def _vertices(planes):
    found = set()
    for triple in combinations(planes, 3):
        columns = list(zip(*triple))
        d = _det(*columns[:3])
        if not d:
            continue
        point = tuple(F(_det(*(columns[3] if j == i else columns[j] for j in range(3))), d)
                      for i in range(3))
        if point not in found and all(x*point[0]+y*point[1]+z*point[2] <= h for x, y, z, h in planes):
            found.add(point)
            yield point


def response(point, x):
    a, b, k = point
    return (a*(1-x)+b*x)/(1-x+k*x)


def solve(*, source, kind, budget_source, black, clear, ratio, rows):
    """Predict one holdout from independent bounded reading pairs."""
    if (not all(isinstance(s, str) and s.strip() for s in (source, budget_source))
            or kind not in ("synthetic", "measured", "published") or not 2 <= len(rows) <= 20
            or sum(r["split"] == "holdout" for r in rows) != 1
            or any(r["split"] not in ("fit", "holdout") for r in rows)):
        raise ValueError("provide provenance and one holdout")
    a, b = interval(black)
    c, d = interval(clear)
    u, v = interval(ratio)
    if not 0 <= a <= b <= c <= d <= 1 or u <= 0:
        raise ValueError("need ordered passive endpoints and a positive ratio")
    planes = [(-1, 0, 0, -a), (1, 0, 0, b), (0, -1, c, 0),
              (0, 1, -d, 0), (0, 0, -1, -u), (0, 0, 1, v)]
    for i, row in enumerate(rows):
        x, y = limits(row["A"], row["error_A"])
        l, h = limits(row["B"], row["error_B"])
        if row["split"] == "holdout":
            held, left, right, low, high = i, x, y, l, h
        else:
            planes.extend([(1-x, x, -h*x, h*(1-x)), (y-1, -y, l*y, -l*(1-y))])
    vertices = list(_vertices(planes))
    result = dict(source=source, kind=kind, budget_source=budget_source, holdout=held,
                  vertices=len(vertices))
    if not vertices:
        return dict(result, status="training_excluded")
    lo, first = min((response(p, left), p) for p in vertices)
    hi, last = max((response(p, right), p) for p in vertices)
    gap = max(F(0), low-hi, lo-high)
    return dict(result, status="excluded" if gap else "compatible",
                prediction=[float(lo), float(hi)], exact=list(map(str, (lo, hi))),
                gap=str(gap), endpoints=[list(map(str, p)) for p in (first, last)])


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
