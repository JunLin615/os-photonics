"""Shared affine dark drift over independent deposition process boxes."""
from fractions import Fraction
from math import isfinite


def _number(x):
    if type(x) not in (float, int) or not isfinite(x):
        raise ValueError("supply finite meter data")
    return Fraction(x)


def _pair(v):
    a, b = map(_number, v)
    if a > b:
        raise ValueError("supply ordered calibration limits")
    return a, b


def _strip(row, span):
    t, c, e = map(_number, (row["time_s"], row["counts"], row["error_counts"]))
    if e < 0:
        raise ValueError("negative count error")
    return c-e, c+e, t, _pair(span)


def _clip(poly, a, b, c):
    """Intersect (gain, rate) polygon with a*g+b*r <= c, allowing points."""
    out = []
    x, y = poly[-1]
    d = a*x+b*y-c
    for u, v in poly:
        f = a*u+b*v-c
        if d*f < 0:
            s = d/(d-f)
            out.append((x+s*(u-x), y+s*(v-y)))
        if f <= 0:
            out.append((u, v))
        x, y, d = u, v, f
    return out


def _project(meter, observations, inner):
    g, h = _pair(meter["gain_counts"])
    r, s = _pair(meter["drift_counts_s"])
    if g <= 0:
        raise ValueError("shared gain must be positive")
    strips = [(*_pair(meter["dark_counts"]), 0, (0, 0))]
    for row in meter["references"]:
        p = row["power"]
        if not 0 <= _number(p) <= 1:
            raise ValueError("invalid standard power fraction")
        strips.append(_strip(row, (p, p)))
    strips.extend(observations)
    # Each lower bound for the offset must lie below every upper bound.
    poly = [(g,r), (g,s), (h,s), (h,r)]
    for low, _, t, x in strips:
        for _, high, u, y in strips:
            poly = _clip(poly, y[1 if inner else 0]-x[0 if inner else 1], u-t, high-low)
            if not poly:
                return None
    gain, rate = poly[0]
    offset = max(low-t*rate-x[0 if inner else 1]*gain for low, _, t, x in strips)
    return dict(id=meter["id"], gain_counts=float(gain), drift_counts_s=float(rate),
                dark_counts=float(offset))


def assess(meters, records, limit):
    """Search the Cartesian product by pruning entire groups of lot boxes."""
    def report(status, witness=None, budget=False):
        return dict(status=status, visited=visited, budget=budget, witness=witness)

    visited = 0
    if type(limit) is not int or limit <= 0:
        raise ValueError("positive integer max_groups required")
    if not meters or len({m["id"] for m in meters}) != len(meters):
        raise ValueError("supply distinct shared instruments")
    for m in meters:
        if not all(isinstance(m[k],str) and m[k].strip() for k in ("id","source")) or not m["references"]:
            raise ValueError("name and source each shared meter with timed references")
        _project(m, [], False)
    groups = []
    for lot, result in records:
        held = lot["role"] == "holdout"
        for v in lot["readings"].values():
            if "time_s" in v:
                _strip(v, (0,1))
        groups.append([(b, b["inside"] and (not held or b["verification"] == "inside"))
                       for b in result["boxes"] if not held or b["verification"] != "excluded"])
    if not all(groups):
        return report("excluded")

    def project(groups, inner):
        data = {m["id"]: [] for m in meters}
        for group,(lot, result) in zip(groups, records):
            for k,v in lot["readings"].items():
                if "time_s" in v:
                    i = result["row_ids"].index(k)
                    span = (min(b["ranges"][i][0] for b,_ in group),
                            max(b["ranges"][i][1] for b,_ in group))
                    data[v["instrument"]].append(_strip(v, span))
        return [_project(m,data[m["id"]],inner) for m in meters]

    pending = [groups]
    possible = False
    while pending and visited < limit:
        groups = pending.pop()
        visited += 1
        if not all(project(groups, False)):
            continue
        chosen = [[b for b in group if b[1]][:1] for group in groups]
        if all(chosen):
            calibration = project(chosen, True)
            if all(calibration):
                boxes = {lot["id"]: group[0][0]["box"] for group,(lot,_) in zip(chosen,records)}
                return report("feasible", dict(calibration=calibration, boxes=boxes))
        k = max(range(len(groups)), key=lambda i: len(groups[i]))
        mid = len(groups[k])//2
        if not mid:
            possible = True
            continue
        for half in (groups[k][mid:], groups[k][:mid]):
            pending.append(groups[:k]+[half]+groups[k+1:])
    return report("possible" if pending or possible else "excluded", budget=bool(pending))
