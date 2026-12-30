"""Hard-error bounds for a linear two-field phase scan. Standard library."""
from fractions import Fraction
from itertools import product
from math import atan2, cos, hypot, isfinite, pi, sin


def _number(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("expected a finite number")
    return Fraction(x)


def _corners(bounds, parity):
    # At fixed mean the cosine and sine coefficients vary independently.
    if parity == "odd":
        if all(lo <= 0 <= hi for lo, hi in bounds[1::2]):
            lo = max(bounds[0][0], -bounds[2][1])
            hi = min(bounds[0][1], -bounds[2][0])
            if lo <= hi:
                for a in {lo, hi}:
                    yield 0, a, 0
        return
    low = max((a+c)/2 for (a, _), (c, _) in zip(bounds, bounds[2:]))
    high = min((b+d)/2 for (_, b), (_, d) in zip(bounds, bounds[2:]))
    if parity == "even":
        low = max(low, bounds[0][0], bounds[2][0])
        high = min(high, bounds[0][1], bounds[2][1])
    means = {low, high}
    for (a, b), (c, d) in zip(bounds, bounds[2:]):
        means.update(((a+d)/2, (b+c)/2))
    for m in sorted(means):
        if low <= m <= high:
            axes = [{max(a-m, m-d), min(b-m, m-c)}
                    for (a, b), (c, d) in zip(bounds, bounds[2:])]
            if parity == "even":
                axes[0] = {0}
            for a, b in product(*axes):
                yield m, a, b


def solve(*, source, quantity, values, errors, center_rad, half_width_rad,
          resolution, parity="none"):
    """One observable, phases 0, pi/2, pi and 3pi/2, independent hard errors."""
    if (not isinstance(source, str) or not source.strip()
            or quantity not in ("axial_N", "torque_Nm", "net_W", "other_W")
            or len(values) != 4 or len(errors) != 4 or parity not in ("none", "odd", "even")
            or _number(half_width_rad) < 0 or _number(resolution) < 0):
        raise ValueError("expected source, quantity, four quadratures and nonnegative limits")
    expected = "odd" if quantity == "axial_N" else "even"
    if parity not in ("none", expected):
        raise ValueError("wrong z-reflection parity for this observable")
    center = float(_number(center_rad))
    bounds = []
    for value, error in zip(values, errors):
        y, e = _number(value), _number(error)
        if e < 0:
            raise ValueError("errors must be nonnegative")
        bounds.append((y-e, y+e))
    vertices = list(_corners(bounds, parity))
    result = dict(source=source, quantity=quantity, parity=parity,
                  center_rad=center, half_width_rad=half_width_rad, resolution=resolution)
    if not vertices:
        return dict(result, status="incompatible", interval=None, sign=None)
    lo, hi = float("inf"), float("-inf")
    for m, a, b in vertices:
        amplitude = hypot(a, b)
        delta = atan2(sin(center), cos(center))-atan2(b, a)
        distance = abs(atan2(sin(delta), cos(delta)))
        low = float(m)+amplitude*cos(min(pi, distance+half_width_rad))
        high = float(m)+amplitude*cos(max(0, distance-half_width_rad))
        if not isfinite(low) or not isfinite(high):
            raise ArithmeticError("nonfinite phase range")
        lo, hi = min(lo, low), max(hi, high)
    sign = 1 if lo > resolution else -1 if hi < -resolution else 0
    return dict(result, status="computed", interval=[lo, hi], sign=sign)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
