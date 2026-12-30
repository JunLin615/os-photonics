"""A phase common to several calibrated harmonic responses, without mirror symmetry."""
from itertools import combinations, product
from math import lcm
from .jones_common import _search
from .jones_interval import _number

AXES = ((1, 0), (0, 1), (-1, 0), (0, -1))


def _rows(channel):
    values, errors = channel["values"], channel["errors"]
    if (channel["quantity"] not in ("axial_N", "torque_Nm", "net_W", "other_W")
            or len(values) != 4 or len(errors) != 4 or not channel["observations"]):
        raise ValueError("expected an axial observable, four quadratures and new readings")

    def bounds(y, e):
        y, e = _number(y), _number(e)
        if e < 0:
            raise ValueError("negative error")
        return y-e, y+e

    for k, (y, e) in enumerate(zip(values, errors)):
        yield k, False, bounds(y, e)
    by_step = {}
    for k, y, e in channel["observations"]:
        if type(k) is not int or k not in range(4):
            raise ValueError("use steps 0 to 3")
        lo, hi = bounds(y, e)
        if k in by_step:
            a, b = by_step[k]
            lo, hi = max(lo, a), min(hi, b)
        by_step[k] = lo, hi
    for k, limits in by_step.items():
        yield k, True, limits


def _cofactors(rows, turn):
    # A row is (1, cos(angle), sin(angle)). Its signed three-row minors
    # annihilate the four model values.
    points = [AXES[(k+turn*rotating) % 4] for k, rotating, _ in rows]
    for i in range(4):
        (a, b), (c, d), (e, f) = points[:i]+points[i+1:]
        yield (-1)**i*((c-a)*(f-b)-(e-a)*(d-b))


def _groups(channel):
    rows = list(_rows(channel))
    if any(lo > hi for _, _, (lo, hi) in rows):
        yield ()
        return
    for subset in combinations(rows, 4):
        # Every cofactor is affine in (cos phi, sin phi). A cross
        # product of two rotating vectors cancels the common rotation.
        columns = list(zip(*(_cofactors(subset, t) for t in (0, 1, 2))))
        alternatives = set()
        bounds = [pair for _, _, pair in subset]
        scale = lcm(*(z.denominator for pair in bounds for z in pair))
        for corner in product(*bounds):
            y = [int(v*scale) for v in corner]
            p, q, r = [sum(v*col[i] for col, v in zip(columns, y)) for i in range(3)]
            alternatives.add((p, 2*q-p-r, r))
        yield alternatives
        yield {(-a, -b, -c) for a, b, c in alternatives}


def solve(*, source, channels, depth, max_boxes=4096):
    """One independent unknown harmonic triple per channel at exact quarter steps."""
    if (not isinstance(source, str) or not source.strip() or not channels
            or type(depth) is not int or depth < 0 or type(max_boxes) is not int or max_boxes < 1
            or len({r["quantity"] for r in channels}) != len(channels)):
        raise ValueError("expected source, distinct channels and valid search limits")
    groups = [g for row in channels for g in _groups(row)]
    # A pi shift maps t to -1/t, reversing the polynomial coefficients.
    opposite = [{(c, -b, a) for a, b, c in g} for g in groups]
    return _search({1: groups, -1: opposite}, source, depth, max_boxes)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
