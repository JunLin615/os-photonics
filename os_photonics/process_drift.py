"""Shared polynomial dark drift over independent deposition process boxes."""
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


def _point(bounds, planes):
    """Incremental 3-D feasibility. A violated cut must meet its boundary."""
    point = [pair[0] for pair in bounds]
    prior = []
    for normal, limit in planes:
        if sum(a*x for a,x in zip(normal,point))>limit:
            if not any(normal):
                return None
            # Solve the active equality for coordinate k. Project previous
            # constraints and both bounds on k into the other two axes.
            k = next(i for i,a in enumerate(normal) if a)
            i,j = [u for u in range(3) if u!=k]
            (a,b),(c,d) = bounds[i],bounds[j]
            poly = [(a,c),(a,d),(b,d),(b,c)]
            axis = [int(u==k) for u in range(3)]
            cuts = [(axis,bounds[k][1]),([-x for x in axis],-bounds[k][0])]
            for n,h in cuts+prior:
                scale = n[k]/normal[k]
                poly = _clip(poly,n[i]-scale*normal[i],n[j]-scale*normal[j],h-scale*limit)
                if not poly:
                    return None
            point[i],point[j] = poly[0]
            point[k] = (limit-normal[i]*point[i]-normal[j]*point[j])/normal[k]
        prior.append((normal,limit))
    return point


def _project(meter, observations, inner, replicated=()):
    g, h = _pair(meter["gain_counts"])
    r, s = _pair(meter["drift_counts_s"])
    if g <= 0:
        raise ValueError("shared gain must be positive")
    strips = [(*_pair(meter["dark_counts"]), Fraction(0), (Fraction(0), Fraction(0)))]
    for row in meter["references"]:
        p = row["power"]
        if not 0 <= _number(p) <= 1:
            raise ValueError("invalid standard power fraction")
        strips.append(_strip(row, (p, p)))
    strips.extend(observations)
    # Each lower bound for the offset must lie below every upper bound.
    def constraints():
        # Replicates share an unknown fraction. Eliminate that fraction
        # within each meter before relaxing the whole optical box.
        for group in replicated:
            for low, _, t, _ in group:
                for _, high, u, _ in group:
                    yield (Fraction(0),u-t,u*u-t*t),high-low
        for low, _, t, x in strips:
            for _, high, u, y in strips:
                a = y[1 if inner else 0]-x[0 if inner else 1]
                yield (a,u-t,u*u-t*t),high-low

    extra = {}
    quadratic = 0
    if "quadratic_counts_s2" in meter:
        bounds = [(g,h),(r,s),_pair(meter["quadratic_counts_s2"])]
        point = _point(bounds,constraints())
        if point is None:
            return None
        gain,rate,quadratic = point
        extra["quadratic_counts_s2"] = float(quadratic)
    else:
        poly = [(g,r), (g,s), (h,s), (h,r)]
        for (a,b,_),c in constraints():
            poly = _clip(poly,a,b,c)
            if not poly:
                return None
        gain, rate = poly[0]
    offset = max(low-t*rate-t*t*quadratic-x[0 if inner else 1]*gain for low, _, t, x in strips)
    return dict(id=meter["id"], gain_counts=float(gain), drift_counts_s=float(rate),
                dark_counts=float(offset),**extra)


def assess(meters, records, limit, repeats=None):
    """Search the Cartesian product by pruning entire groups of lot boxes."""
    def report(status, witness=None, budget=False):
        return dict(status=status, visited=visited, budget=budget, witness=witness)

    repeats = repeats or {}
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
        for k,v in lot["readings"].items():
            if "time_s" in v:
                for obs in [v]+repeats.get((lot["id"],k),[]):
                    _strip(obs, (0,1))
        groups.append([(b, b["inside"] and (not held or b["verification"] == "inside"))
                       for b in result["boxes"] if not held or b["verification"] != "excluded"])
    if not all(groups):
        return report("excluded")

    def project(groups, inner):
        data = {m["id"]: {} for m in meters}
        for group,(lot, result) in zip(groups, records):
            for k,v in lot["readings"].items():
                if "time_s" in v:
                    i = result["row_ids"].index(k)
                    span = (min(b["ranges"][i][0] for b,_ in group),
                            max(b["ranges"][i][1] for b,_ in group))
                    key = lot["id"],k
                    for obs in [v]+repeats.get(key,[]):
                        data[obs["instrument"]].setdefault(key,[]).append(_strip(obs,span))
        projections = []
        for m in meters:
            rows = data[m["id"]].values()
            projections.append(_project(m,[v for row in rows for v in row],inner,
                                        [row for row in rows if len(row)>1]))
        return projections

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
