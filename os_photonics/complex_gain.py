"""Common complex receiver gain with closed deterministic error disks."""
from fractions import Fraction
from itertools import combinations
from math import isfinite, sqrt


def _real(v):
    if type(v) not in (int, float) or not isfinite(v):
        raise ValueError("expected finite number")
    return Fraction(str(v))


def _pair(z):
    if not isinstance(z, (list, tuple)) or len(z) != 2:
        raise ValueError("expected [real, imaginary]")
    return tuple(map(_real, z))


def _disk(predicted, observed, error):
    a,b = _pair(predicted)
    c,d = _pair(observed)
    radius = _real(error)
    if radius < 0:
        raise ValueError("negative error")
    den = a*a+b*b
    if not den:
        return c*c+d*d <= radius*radius
    return (a*c+b*d)/den, (a*d-b*c)/den, radius*radius/den


def _points(disks):
    # Represent coordinates as (x,y) + sqrt(q)*(u,v).
    for x,y,_ in disks:
        yield x,y,0,0,0
    for (a,b,r),(c,d,s) in combinations(disks, 2):
        dx,dy = c-a,d-b
        den = dx*dx+dy*dy
        if not den:
            continue
        t = (den+r-s)/(2*den)
        q = r/den-t*t
        if q >= 0:
            yield a+t*dx, b+t*dy, -dy, dx, q
            yield a+t*dx, b+t*dy, dy, -dx, q


def _inside(point, disk):
    x,y,u,v,q = point
    a,b,r = disk
    # Sign of h + k sqrt(q) without rounding a near-tangency.
    h = (x-a)**2+(y-b)**2+q*(u*u+v*v)-r
    k = 2*((x-a)*u+(y-b)*v)
    if k >= 0:
        return h <= 0 and h*h >= k*k*q
    return h <= 0 or h*h <= k*k*q


def _witness(rows, *, average=False):
    if False in rows:
        return None
    disks = list(dict.fromkeys(row for row in rows if row is not True))
    feasible = []
    for point in _points(disks):
        if all(_inside(point, disk) for disk in disks):
            x,y,u,v,q = point
            value = [float(x)+float(u)*sqrt(q), float(y)+float(v)*sqrt(q)]
            if not average:
                return value
            feasible.append(value)
    if feasible:
        # Convex combinations stay feasible before rounding. Favor an
        # interior witness for replay with an independent field solver.
        return [sum(col)/len(feasible) for col in zip(*feasible)]
    return None


def compare(*, source, gain_center, gain_error, readings):
    """Return fit and joint existence tests, with approximate gain witnesses."""
    if (not isinstance(source, str) or not source.strip() or not isinstance(readings, list)
            or not 2 <= len(readings) <= 32
            or {r["split"] for r in readings} != {"fit", "holdout"}):
        raise ValueError("expected source and 2–32 fit and holdout readings")
    prior = _disk([1,0], gain_center, gain_error)
    fit, held = [prior], []
    for index, row in enumerate(readings):
        disk = _disk(row["predicted"], row["observed"], row["error"])
        if row["split"] == "fit":
            fit.append(disk)
        else:
            held.append((index, disk))
    result = dict(source=source, fit_gain=_witness(fit),
                  independent_fit=all(_witness([prior, d]) is not None for d in fit[1:]))
    if result["fit_gain"] is None:
        return dict(result, status="fit_mismatch")
    checks = [dict(index=i, gain=_witness(fit+[d])) for i,d in held]
    joint = _witness(fit+[d for _,d in held])
    return dict(result, status="not_excluded" if joint is not None else "holdout_mismatch",
                holdout=checks, joint_gain=joint)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(compare(**json.load(sys.stdin)), allow_nan=False))
