"""Full-span post-hoc transfer. See docs/paired.md and #7 8235134828."""
from fractions import Fraction as F
import json
from os_photonics.paired_global import solve
from os_photonics.paired import limits
from filter_shape import request


def replay(query, result):
    y = F(result["intercept"])
    m = F(result["slope"])
    t = F(result.get("switch", "1"))
    k, h = map(F, result.get("curvatures", ["0", "0"]))
    assert max(abs(k), abs(h)) == F(result["upper"])
    assert 0 <= F(result["upper"])-F(result["lower"]) < F(1, 10**10)

    def at(s):
        p, q = min(s, t), max(s-t, 0)
        v, w = m+k*p, m+k*p+h*q
        assert min(m, v, w) >= 0
        return y+(m+v)*p/2+(v+w)*q/2

    assert 0 <= at(F(0)) <= at(F(1)) <= 1
    for r in query["rows"]:
        l, u = limits(r["A"], r["error_A"])
        a, b = limits(r["B"], r["error_B"])
        assert at(l) <= b and at(u) >= a


if __name__ == "__main__":
    for error in (0., .000005, .0005):
        q = request(error)
        r = solve(**q)
        if "upper" in r:
            replay(q, r)
        print(json.dumps(dict(query=q, result=r)))
