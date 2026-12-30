"""Minimum curvature of a monotone transfer on the span of three input boxes."""
from fractions import Fraction as Q
import json
import sys
from .paired import limits


def _line(boxes):
    # Lower / upper lines for the intercept at nonnegative gain g.
    lo = [(Q(0), boxes[0][0])]+[(c, b) for a, b, c, d in boxes]
    hi = [(Q(1), boxes[-1][1])]+[(d, a) for a, b, c, d in boxes]
    left, right = Q(0), Q(1)/(boxes[-1][1]-boxes[0][0])
    for y, x in lo:
        for v, u in hi:
            if x > u:
                left = max(left, (y-v)/(x-u))
            elif x < u:
                right = min(right, (y-v)/(x-u))
            elif y > v:
                return None
    if left <= right:
        return max(y-left*x for y, x in lo), left, Q(0)


def _quadratic(points):
    (x, y), (u, v), (z, w) = points
    first = (v-y)/(u-x)
    second = ((w-v)/(z-u)-first)/(z-x)
    return y-first*x+second*x*u, first-second*(x+u), second


def solve(*, source, kind, budget_source, rows):
    """Three ordered, disjoint A intervals. Never infer a detector error model."""
    if (kind not in ("synthetic", "published", "measured") or len(rows) != 3
            or not all(isinstance(s, str) and s.strip() for s in (source, budget_source))):
        raise ValueError("supply provenance, error assumptions and three ordered rows")
    boxes = [(*limits(r["A"], r["error_A"]), *limits(r["B"], r["error_B"])) for r in rows]
    if any(x[1] >= y[0] for x, y in zip(boxes, boxes[1:])):
        raise ValueError("require strictly separated A windows in increasing order")
    report = dict(source=source, kind=kind, budget_source=budget_source,
                  domain_A=list(map(str, (boxes[0][0], boxes[-1][1]))))
    if any(x[2] > y[3] for i, x in enumerate(boxes) for y in boxes[i+1:]):
        return dict(report, status="excluded_monotone")
    # f(A_lo) <= B_hi and f(A_hi) >= B_lo are necessary and
    # sufficient for a continuous nondecreasing f to meet a box.
    lower = [(b, c) for a, b, c, d in boxes]
    upper = [(a, d) for a, b, c, d in boxes]
    convex = _quadratic([lower[0], upper[1], lower[2]])
    concave = _quadratic([upper[0], lower[1], upper[2]])
    candidate = convex if convex[2] > 0 else concave if concave[2] < 0 else _line(boxes)
    bound = 2*max(Q(0), convex[2], -concave[2])
    report.update(lower_exact=str(bound), lower=float(bound))
    if candidate is None:
        return dict(report, status="unresolved")
    h, g, c = candidate

    def value(x):
        return h+x*(g+x*c)

    left, right = boxes[0][0], boxes[-1][1]
    if (min(g+2*c*left, g+2*c*right) < 0 or value(left) < 0 or value(right) > 1
            or any(value(x) < y for x, y in lower) or any(value(x) > y for x, y in upper)
            or abs(2*c) != bound):
        return dict(report, status="unresolved")
    return dict(report, status="attained", coefficients=list(map(str, candidate)))


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
