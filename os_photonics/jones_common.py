"""Existence of a shared unknown phase given independent quadrature errors."""
from fractions import Fraction
from math import lcm
from .jones_interval import _corners, _number


def _constraints(row, direction):
    quantity = row["quantity"]
    parity = row.get("parity", "none")
    expected = "odd" if quantity == "axial_N" else "even"
    if (quantity not in ("axial_N", "torque_Nm", "net_W", "other_W")
            or parity not in ("none", expected)
            or len(row["values"]) != 4 or len(row["errors"]) != 4):
        raise ValueError("invalid quantity, parity or quadrature count")
    bounds = []
    for value, error in zip(row["values"], row["errors"]):
        y, e = _number(value), _number(error)
        if e < 0:
            raise ValueError("negative calibration error")
        bounds.append((y-e, y+e))
    reading, error = _number(row["reading"]), _number(row["error"])
    if error < 0:
        raise ValueError("negative reading error")
    vertices = list(_corners(bounds, parity))
    # In either chart, y(t)-bound has sign of a quadratic. At fixed
    # t the allowed y fill an interval, so min <= hi and max >= lo
    # can use different coefficient corners.
    for sign in (1, -1):
        alternatives = set()
        for m, a, b in vertices:
            k = m-reading-sign*error
            coeff = (k+direction*a, direction*2*b, k-direction*a)
            scale = lcm(*(q.denominator for q in coeff))
            alternatives.add(tuple(int(q*scale)*sign for q in coeff))
        yield alternatives


def _state(groups, i, d):
    """Classify [i/d,(i+1)/d]. Return a witness numerator or failure."""
    # Endpoints and the cross coefficient in the quadratic Bernstein basis.
    candidates = {0, 1, 2}
    for group in groups:
        possible = False
        valid = set()
        for a, b, c in group:
            left = a*d*d+b*i*d+c*i*i
            slope = b*d+2*c*i
            right = left+slope+c
            if min(left, right, 2*left+slope) <= 0:
                possible = True
            if left <= 0:
                valid.add(0)
            if 4*left+2*slope+c <= 0:
                valid.add(1)
            if right <= 0:
                valid.add(2)
            if possible and candidates <= valid:
                break
        if not possible:
            return "empty", None
        candidates &= valid
    if candidates:
        return "witness", 2*i+min(candidates)
    return "unknown", None


def solve(*, source, channels, depth, max_boxes=4096):
    """Check any phase on the circle. All numeric inputs use exact binary values."""
    if (not isinstance(source, str) or not source.strip() or not channels
            or type(depth) is not int or depth < 0 or type(max_boxes) is not int or max_boxes < 1):
        raise ValueError("expected source, nonempty channels and valid search limits")
    if len({r["quantity"] for r in channels}) != len(channels):
        raise ValueError("one calibration and reading per independent quantity")
    charts = {s: [group for row in channels for group in _constraints(row, s)] for s in (1, -1)}
    return _search(charts, source, depth, max_boxes)


def _search(charts, source, depth, max_boxes):
    stack = [(s, i, 1, 0) for s in (-1, 1) for i in (-1, 0)]
    count = 0
    pending = 0
    while stack and count < max_boxes:
        sign, i, d, level = stack.pop()
        count += 1
        kind, numerator = _state(charts[sign], i, d)
        if kind == "witness":
            t = Fraction(numerator, 2*d)
            return dict(source=source, status="compatible", boxes=count,
                        cosine=str(sign*(1-t*t)/(1+t*t)), sine=str(sign*2*t/(1+t*t)))
        if kind == "unknown":
            if level == depth:
                pending += 1
            else:
                stack.extend((sign, j, 2*d, level+1) for j in (2*i, 2*i+1))
    pending += len(stack)
    return dict(source=source, status="unresolved" if pending else "incompatible",
                boxes=count, pending=pending)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
