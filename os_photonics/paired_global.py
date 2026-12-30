"""Full-domain curvature bounds from a dual tent pair and a C1 witness."""
from fractions import Fraction as F
from .paired import limits
from .paired_curvature import _line


def solve(*, source, kind, budget_source, rows):
    """Three increasing windows. The lower bound targets one curvature switch."""
    if (kind not in ("synthetic", "published", "measured") or len(rows) != 3
            or not all(isinstance(s, str) and s.strip() for s in (source, budget_source))):
        raise ValueError("need provenance and three windows")
    boxes = [(*limits(r["A"], r["error_A"]), *limits(r["B"], r["error_B"])) for r in rows]
    if boxes[0][0] <= 0 or any(x[1] >= y[0] for x, y in zip(boxes, boxes[1:])):
        raise ValueError("need disjoint increasing positive input windows")
    out = dict(source=source, kind=kind, budget_source=budget_source, status="unresolved")
    a, b, c = boxes[0][0], boxes[1][1], boxes[2][0]
    x, y, z = boxes[0][3], boxes[1][2], boxes[2][3]
    d = (y-x)/(b-a)-x/a
    e = (y-x)/(b-a)-(z-y)/(c-b)
    unit = (F(0), F(0), F(0), F(1))
    line = _line([unit]+boxes+[(F(1), F(1), F(0), F(1))])
    if line:
        return dict(out, status="attained", lower="0", upper="0",
                    intercept=str(line[0]), slope=str(line[1]))
    if d <= 0 or e <= 0:
        return out

    # Tent areas on opposite sides of a switch t in (a,b).
    def areas(t):
        r = (b-t)**2/(2*(b-a))
        l = (t-a)**2/(2*(b-a))
        return b/2-r, r, l, (c-a)/2-l

    def cross(t):
        u, v, w, q = areas(t)
        return e*(u-v)-d*(q-w)

    left, right = a, b
    if not cross(left) < 0 < cross(right):
        return out
    for _ in range(48):
        mid = (left+right)/2
        if cross(mid) < 0:
            left = mid
        else:
            right = mid
    t = (left+right)/2
    u, v, w, q = areas(t)
    weight = (b-t)/(t-a)
    lower = (d+weight*e)/(u-v+weight*(q-w))
    out.update(lower=str(lower), weight=str(weight), switch=str(t))
    determinant = u*q-v*w
    if not determinant:
        return out
    first, last = (d*q+v*e)/determinant, (-u*e-w*d)/determinant
    slope = x/a-first*a/2

    def value(s):
        return slope*s+first*s*s/2+(last-first)*max(0, s-t)**2/2

    if (min(slope, slope+first*t, slope+first*t+last*(1-t)) < 0 or value(1) > 1
            or any(value(l) > h or value(r) < g for l, r, g, h in boxes)):
        return out
    upper = max(abs(first), abs(last))
    if upper < lower:
        raise ArithmeticError("inconsistent curvature bounds")
    return dict(out, status="bounded", upper=str(upper), intercept="0", slope=str(slope),
                curvatures=[str(first), str(last)])
