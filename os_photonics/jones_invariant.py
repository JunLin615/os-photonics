"""Necessary squared-duty test for complementary quarter-cycle exposures."""
from .jones_affine import _rows
from .jones_interval import _number


def _square(lo, hi):
    return (0 if lo <= 0 <= hi else min(lo*lo, hi*hi), max(lo*lo, hi*hi))


def _difference(a, b):
    return _square(a[0]-b[1], a[1]-b[0])


def _bounds(channel):
    if sorted(row[0] for row in channel["observations"]) != [0, 1]:
        raise ValueError("need one reading for each complementary gate")
    # Gate choice here only labels rows. No timing inflation.
    rows = list(_rows(channel, (1, 0)))
    a, b, c, d, y, z = (limits for _, _, limits in rows)
    x2 = _difference(a, c)
    y2 = _difference(b, d)
    # The tighter of the two opposite sums bounds twice the mean.
    mean = (max(a[0]+c[0], b[0]+d[0]), min(a[1]+c[1], b[1]+d[1]))
    if mean[0] > mean[1]:
        return None
    total = _difference((y[0]+z[0], y[1]+z[1]), mean)
    diff = _difference(y, z)
    # D=(f-g)^2 = 2(A²+B²) - (f+g)^2, with f,g centered
    # quarter-separated samples. Thus (y-z)^2 = (2w-1)^2 D.
    lower = max(0, (x2[0]+y2[0])/2-total[1])
    upper = (x2[1]+y2[1])/2-total[0]
    if upper < 0 or diff[0] > upper:
        return None
    return (diff[0]/upper if upper else 0, min(1, diff[1]/lower) if lower else 1)


def _interval(plateau_weight, weight_radius, weight_pilot):
    center, radius = map(_number, (plateau_weight, weight_radius))
    lo, hi = center-radius, center+radius
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid weight interval")
    if weight_pilot is not None:
        value, error = map(_number, weight_pilot)
        if error < 0:
            raise ValueError("negative pilot error")
        lo, hi = max(lo, value-error), min(hi, value+error)
    return lo, hi


def screen(*, channels, plateau_weight, weight_radius, weight_pilot=None):
    """Exclude inconsistent inputs or return unresolved with necessary (2w-1)² limits."""
    if not channels or len({r["quantity"] for r in channels}) != len(channels):
        raise ValueError("expected distinct channels")
    lo, hi = _interval(plateau_weight, weight_radius, weight_pilot)
    pairs = [_bounds(row) for row in channels]
    if lo > hi or None in pairs:
        return dict(status="incompatible")
    pairs.append(_square(2*lo-1, 2*hi-1))
    lower = max(pair[0] for pair in pairs)
    upper = min(pair[1] for pair in pairs)
    if lower > upper:
        return dict(status="incompatible")
    return dict(status="unresolved", squared_imbalance=[str(lower), str(upper)])


def _add(a, b):
    return a[0]+b[0], a[1]+b[1]


def _subtract(a, b):
    return a[0]-b[1], a[1]-b[0]


def _multiply(a, b):
    terms = [x*y for x in a for y in b]
    return min(terms), max(terms)


def _phase_box(channel, imbalance):
    rows = list(_rows(channel, (1, 0)))
    a, b, c, d = (limits for _, _, limits in rows[:4])
    observed = {key: limits for key, _, limits in rows[4:]}
    y, z = observed[1, 0], observed[0, 1]
    ac, bd = _add(a, c), _add(b, d)
    mean = max(ac[0], bd[0]), min(ac[1], bd[1])
    total = _multiply(imbalance, _subtract(_add(y, z), mean))
    difference = _subtract(y, z)
    x, v = _subtract(a, c), _subtract(b, d)
    plus, minus = _add(x, v), _subtract(x, v)
    # (x,v)=(2A,2B). The first two coordinates represent
    # 4(2w-1)(A²+B²) times the common phase vector.
    return (_add(_multiply(plus, total), _multiply(minus, difference)),
            _subtract(_multiply(plus, difference), _multiply(minus, total)),
            _add(_square(*x), _square(*v)))


def cross_screen(*, channels, plateau_weight, weight_radius, weight_pilot=None):
    """Intersect squared-duty necessary conditions with shared-phase pair tests."""
    from itertools import combinations

    result = screen(channels=channels, plateau_weight=plateau_weight,
                    weight_radius=weight_radius, weight_pilot=weight_pilot)
    if result["status"] == "incompatible":
        return result
    lo, hi = _interval(plateau_weight, weight_radius, weight_pilot)
    boxes = [_phase_box(row, (2*lo-1, 2*hi-1)) for row in channels]
    for i, j in combinations(range(len(boxes)), 2):
        left, right = boxes[i], boxes[j]
        for k in (0, 1):
            low, high = _subtract(_multiply(left[k], right[2]), _multiply(right[k], left[2]))
            if low > 0 or high < 0:
                return dict(status="incompatible", conflict=[i, j], coordinate=k)
    return result


def solve(*, source, channels, plateau_weight, weight_radius, depth, weight_pilot=None,
          max_boxes=4096, weight_depth=16, max_weight_boxes=128):
    """Report both necessary tests and the full search with the same data."""
    from .jones_affine import solve as fit

    if plateau_weight is None:
        raise ValueError("specify a nominal first gate weight")
    args = dict(channels=channels, plateau_weight=plateau_weight,
                weight_radius=weight_radius, weight_pilot=weight_pilot)
    squared = screen(**args)
    shared = cross_screen(**args)
    full = fit(**args, source=source, depth=depth, max_boxes=max_boxes,
               weight_depth=weight_depth, max_weight_boxes=max_weight_boxes)
    status = full["status"]
    if shared["status"] == "incompatible":
        if status == "compatible":
            raise ArithmeticError("necessary condition contradicts witness")
        status = "incompatible"
    return dict(source=source, status=status, squared=squared, shared=shared, search=full)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
