"""Global convexity and concavity of monotone passive reading transfers."""
from fractions import Fraction as F
from .paired import limits


def _concave(boxes):
    # Minimum ordinates at right endpoints. Monotonicity carries the
    # last lower bound to x=1. The majorant starts at zero or higher.
    floor = {F(0): F(0), F(1): F(0)}
    for _, right, low, _ in boxes:
        floor[right] = max(floor.get(right, F(0)), low)
    floor[F(1)] = max(floor.values())
    hull = []
    for x, y in sorted(floor.items()):
        while len(hull) >= 2:
            (a, u), (b, v) = hull[-2:]
            if (v-u)*(x-b) > (y-v)*(b-a):
                break
            hull.pop()
        hull.append((x, y))
    for i, (left, _, _, high) in enumerate(boxes):
        for (a, u), (b, v) in zip(hull, hull[1:]):
            if a <= left <= b:
                gap = u+(v-u)*(left-a)/(b-a)-high
                if gap > 0:
                    return dict(status="excluded", index=i, gap=str(gap),
                                chord=[[str(a), str(u)], [str(b), str(v)]])
                break
    return dict(status="compatible", knots=[[str(a), str(u)] for a, u in hull])


def solve(*, source, kind, budget_source, rows):
    """Use all rows jointly for diagnosis on [0,1], without extrapolation outside it."""
    if (not all(isinstance(x, str) and x.strip() for x in (source, budget_source))
            or kind not in ("synthetic", "published", "measured") or not rows):
        raise ValueError("provide source, budget and observations")
    boxes = [(*limits(r["A"], r["error_A"]), *limits(r["B"], r["error_B"])) for r in rows]
    concave = _concave(boxes)
    convex = _concave([(1-b, 1-a, 1-v, 1-u) for a, b, u, v in boxes])
    key = "knots" if "knots" in convex else "chord"
    convex[key] = [[str(1-F(x)), str(1-F(y))] for x, y in reversed(convex[key])]
    return dict(source=source, kind=kind, budget_source=budget_source, concave=concave, convex=convex)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
