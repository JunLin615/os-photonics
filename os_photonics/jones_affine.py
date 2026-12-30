"""A phase common to several calibrated harmonic responses, without mirror symmetry."""
from itertools import combinations
from math import lcm
from .jones_common import _search
from .jones_interval import _number

AXES = ((1, 0), (0, 1), (-1, 0), (0, -1))


def _rows(channel, gate=None):
    values, errors = channel["values"], channel["errors"]
    if (channel["quantity"] not in ("axial_N", "torque_Nm", "net_W", "other_W")
            or len(values) != 4 or len(errors) != 4 or not channel["observations"]):
        raise ValueError("expected an axial observable, four quadratures and new readings")

    def bounds(y, e):
        y, e = _number(y), _number(e)
        if e < 0:
            raise ValueError("negative error")
        return y-e, y+e

    intervals = [bounds(y, e) for y, e in zip(values, errors)]
    for k, pair in enumerate(intervals):
        yield AXES[k], False, pair
    inflation = 0
    if gate is not None:
        w, width = gate
        # 2 max(|A|,|B|) bounds the two quarter-separated responses'
        # difference for every common unknown phase.
        inflation = width*max(max(abs(a-d), abs(b-c))
                              for (a,b), (c,d) in zip(intervals, intervals[2:]))
    by_step = {}
    for k, y, e in channel["observations"]:
        if gate is not None:
            if type(k) is not int or k not in (0, 1):
                raise ValueError("expected plateaus labeled 0 or 1")
            k = (w, 1-w) if k == 0 else (1-w, w)
        elif type(k) is int and k in range(4):
            k = AXES[k]
        elif isinstance(k, (list, tuple)) and len(k) == 2:
            k = tuple(_number(v) for v in k)
            if k[0]**2+k[1]**2 > 1:
                raise ValueError("mean phasor outside the unit disk")
        else:
            raise ValueError("use steps 0 to 3 or a mean phasor pair")
        lo, hi = bounds(y, e)
        lo, hi = lo-inflation, hi+inflation
        if k in by_step:
            a, b = by_step[k]
            lo, hi = max(lo, a), min(hi, b)
        by_step[k] = lo, hi
    for k, limits in by_step.items():
        yield k, True, limits


def _cofactors(rows, turn):
    # A row is (1, cos(angle), sin(angle)). Its signed three-row minors
    # annihilate the four model values.
    u, v = AXES[turn]
    points = [(u*x-v*y, v*x+u*y) if rotating else (x, y)
              for (x, y), rotating, _ in rows]
    for i in range(4):
        (a, b), (c, d), (e, f) = points[:i]+points[i+1:]
        yield (-1)**i*((c-a)*(f-b)-(e-a)*(d-b))


def _groups(channel, gate=None):
    rows = list(_rows(channel, gate))
    if any(lo > hi for _, _, (lo, hi) in rows):
        yield ()
        return
    # Clear the two coordinate columns and the reading column once.
    # Every four-row determinant gains the same positive factor D² S.
    d = lcm(*(v.denominator for point, _, _ in rows for v in point))
    scale = lcm(*(v.denominator for _, _, pair in rows for v in pair))
    integers = [((int(d*x), int(d*y)), rotates, (int(scale*lo), int(scale*hi)))
                for (x, y), rotates, (lo, hi) in rows]
    for subset in combinations(integers, 4):
        # Each minor is affine in the common rotation. Accumulate its
        # two endpoint contributions and deduplicate partial sums.
        alternatives = {(0, 0, 0)}
        columns = zip(*(_cofactors(subset, t) for t in (0, 1, 2)))
        for (p, q, r), (_, _, bounds) in zip(columns, subset):
            terms = [(v*p, v*(2*q-p-r), v*r) for v in bounds]
            alternatives = {(a+x, b+y, c+z) for a, b, c in alternatives
                            for x, y, z in terms}
        yield alternatives
        yield {(-a, -b, -c) for a, b, c in alternatives}


def solve(*, source, channels, depth, max_boxes=4096, plateau_weight=None,
          weight_radius=0, weight_depth=16, max_weight_boxes=128, weight_pilot=None):
    """One independent unknown harmonic triple per channel with known phase averages."""
    if (not isinstance(source, str) or not source.strip() or not channels
            or type(depth) is not int or depth < 0 or type(max_boxes) is not int or max_boxes < 1
            or len({r["quantity"] for r in channels}) != len(channels)):
        raise ValueError("expected source, distinct channels and valid search limits")
    radius = _number(weight_radius)
    if plateau_weight is None:
        if radius or weight_pilot is not None:
            raise ValueError("specify a plateau weight with its radius")
        return _fit(source, channels, depth, max_boxes)
    center = _number(plateau_weight)
    if (radius < 0 or not 0 <= center-radius <= center+radius <= 1
            or type(weight_depth) is not int or weight_depth < 0
            or type(max_weight_boxes) is not int or max_weight_boxes < 1):
        raise ValueError("invalid plateau weight interval or search limits")
    if weight_pilot is not None:
        if not isinstance(weight_pilot, (tuple, list)) or len(weight_pilot) != 2:
            raise ValueError("expected [fraction, absolute error]")
        value, error = map(_number, weight_pilot)
        if error < 0:
            raise ValueError("negative pilot error")
        lo = max(center-radius, value-error)
        hi = min(center+radius, value+error)
        if lo > hi:
            # Validate channel inputs even if the time evidence conflicts.
            for channel in channels:
                list(_rows(channel, (center, radius)))
            return dict(source=source, status="incompatible", reason="weight_pilot",
                        weight_boxes=0, pending_weight=0)
        center, radius = (lo+hi)/2, (hi-lo)/2
    stack = [(center, radius, 0)]
    pending = count = 0
    while stack and count < max_weight_boxes:
        w, width, level = stack.pop()
        count += 1
        outer = _fit(source, channels, depth, max_boxes, (w, width))
        if outer["status"] == "incompatible":
            continue
        inner = _fit(source, channels, depth, max_boxes, (w, 0)) if width else outer
        if inner["status"] == "compatible":
            return dict(inner, weight=str(w), weight_boxes=count)
        if not width or level == weight_depth:
            pending += 1
        else:
            stack.extend((w+s*width/2, width/2, level+1) for s in (1, -1))
    pending += len(stack)
    return dict(source=source, status="unresolved" if pending else "incompatible",
                weight_boxes=count, pending_weight=pending)


def _fit(source, channels, depth, max_boxes, gate=None):
    groups = [g for row in channels for g in _groups(row, gate)]
    # A pi shift maps t to -1/t, reversing the polynomial coefficients.
    opposite = [{(c, -b, a) for a, b, c in g} for g in groups]
    return _search({1: groups, -1: opposite}, source, depth, max_boxes)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
