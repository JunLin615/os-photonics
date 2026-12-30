"""Exact shared phase and calibration for mirror-symmetric quadrature exposures."""
from math import lcm
from .jones_common import _search
from .jones_interval import _number


def _scaled(a, b, c):
    # (a + b cos phi + c sin phi) times the positive chart denominator.
    scale = lcm(a.denominator, b.denominator, c.denominator)
    return int((a+b)*scale), int(2*c*scale), int((a-b)*scale)


def _channel(row, chart):
    name = row["quantity"]
    if (name not in ("axial_N", "torque_Nm", "net_W", "other_W")
            or len(row["values"]) != 4 or len(row["errors"]) != 4
            or not row["observations"]):
        raise ValueError("expected a mirror quantity, four calibrations and new readings")
    odd = name == "axial_N"
    # Unit vectors for cos(phi + k*pi/2) or sin(phi + k*pi/2).
    angles = [(chart, 0), (0, -chart), (-chart, 0), (0, chart)]
    if not odd:
        angles = angles[-1:]+angles[:-1]
    rows = []

    def add(q, value, error):
        y, e = _number(value), _number(error)
        if e < 0:
            raise ValueError("negative reading error")
        rows.append((q, y-e, y+e))

    for k, (y, e) in enumerate(zip(row["values"], row["errors"])):
        add((angles[k][0]*chart, 0, 0), y, e)
    for turn, y, e in row["observations"]:
        if type(turn) is not int or turn not in range(4):
            raise ValueError("phase step must be 0, 1, 2 or 3 quarter turns")
        add((0, *angles[turn]), y, e)

    # Eliminate M in lo <= M + q*B <= hi. Odd force fixes M=0.
    # Each remaining inequality is A(phi)*B >= d.
    limits = {}

    def require(q, bound):
        limits[q] = max(limits.get(q, bound), bound)

    if odd:
        for q, lo, hi in rows:
            require(q, lo)
            require(tuple(-v for v in q), -hi)
    else:
        for p, lo, _ in rows:
            for q, _, hi in rows:
                require(tuple(x-y for x, y in zip(p, q)), lo-hi)

    lower = max(d/a for (a,b,c), d in limits.items() if a > 0 and b == c == 0)
    upper = min(d/a for (a,b,c), d in limits.items() if a < 0 and b == c == 0)
    if lower > upper:
        yield ()
        return
    active = []
    for q, d in limits.items():
        a, b, c = q
        if b == c == 0:
            if a == 0 and d > 0:
                yield ()
                return
            continue
        # Include the A=0 case explicitly via the finite calibration bounds.
        yield tuple(_scaled(d-a*v, -b*v, -c*v) for v in (lower, upper))
        active.append((q, d))
    for p, d in active:
        for q, e in active:
            if p != q:
                # If p>0 and q<0 then d/p <= e/q, i.e. e*p-d*q <= 0.
                yield (_scaled(*p), _scaled(*(-v for v in q)),
                       _scaled(*(e*x-d*y for x, y in zip(p, q))))


def solve(*, source, channels, depth, max_boxes=4096):
    """Opposed x and y, equal magnitude, z mirror and rotation order >=3."""
    if (not isinstance(source, str) or not source.strip() or not channels
            or type(depth) is not int or depth < 0 or type(max_boxes) is not int or max_boxes < 1
            or len({r["quantity"] for r in channels}) != len(channels)):
        raise ValueError("expected source, distinct channels and valid search limits")
    charts = {s: [g for row in channels for g in _channel(row, s)] for s in (1, -1)}
    return _search(charts, source, depth, max_boxes)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
