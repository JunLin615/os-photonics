"""Post-hoc NBS Table 2 shape diagnostics. See docs/paired.md, #7 8235101678."""
import json
import numpy as np
from scipy.optimize import linprog
from os_photonics.paired_shape import solve


def request(e):
    return dict(source="https://doi.org/10.6028/jres.076A.040 Table 2", kind="published",
                budget_source=f"assumed independent half widths {e}",
                rows=[dict(A=x, B=y, error_A=e, error_B=e)
                      for x, y in ((.10399, .10303), (.31362, .31211), (.58981, .58588))])


def lp(query, name):
    edges = [(r["A"]-r["error_A"], r["A"]+r["error_A"],
              r["B"]-r["error_B"], r["B"]+r["error_B"]) for r in query["rows"]]
    x = sorted({0., 1.}.union(*(e[:2] for e in edges)))
    a = np.eye(len(x))
    slopes = np.diff(a, axis=0)/np.diff(x)[:, None]
    sign = 1 if name == "concave" else -1
    matrix = np.vstack((-slopes, sign*np.diff(slopes, axis=0)))
    rhs = [0.]*len(matrix)
    for l, h, u, v in edges:
        matrix = np.vstack((matrix, a[x.index(l)], -a[x.index(h)]))
        rhs.extend([v, -u])
    r = linprog(np.zeros(len(x)), A_ub=matrix, b_ub=rhs, bounds=(0, 1), method="highs")
    assert r.status in (0, 2)
    return r.success


if __name__ == "__main__":
    for name in ("concave", "convex"):
        for e in (0., .000005, .0005):
            query = request(e)
            out = solve(**query)[name]
            assert lp(query, name) == (out["status"] == "compatible")
            print(json.dumps(dict(shape=name, query=query, result=out)))
        lo, hi = 0., .001
        for _ in range(24):
            m = (lo+hi)/2
            if solve(**request(m))[name]["status"] == "compatible":
                hi = m
            else:
                lo = m
        left, right = [solve(**request(e))[name] for e in (lo, hi)]
        assert left["status"] == "excluded" and right["status"] == "compatible"
        print(json.dumps(dict(shape=name, bracket=[lo, hi], left=left, right=right)))
