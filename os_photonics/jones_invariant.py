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


def screen(*, channels, plateau_weight, weight_radius, weight_pilot=None):
    """Exclude inconsistent inputs or return unresolved with necessary (2w-1)² limits."""
    if not channels or len({r["quantity"] for r in channels}) != len(channels):
        raise ValueError("expected distinct channels")
    center, radius = map(_number, (plateau_weight, weight_radius))
    lo, hi = center-radius, center+radius
    if not 0 <= lo <= hi <= 1:
        raise ValueError("invalid weight interval")
    if weight_pilot is not None:
        value, error = map(_number, weight_pilot)
        if error < 0:
            raise ValueError("negative pilot error")
        lo, hi = max(lo, value-error), min(hi, value+error)
    pairs = [_bounds(row) for row in channels]
    if lo > hi or None in pairs:
        return dict(status="incompatible")
    pairs.append(_square(2*lo-1, 2*hi-1))
    lower = max(pair[0] for pair in pairs)
    upper = min(pair[1] for pair in pairs)
    if lower > upper:
        return dict(status="incompatible")
    return dict(status="unresolved", squared_imbalance=[str(lower), str(upper)])
