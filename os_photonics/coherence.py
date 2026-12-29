"""Fixed angular-grid inference with a common gain and additive background."""
from math import isfinite
from . import solve


def _interval(pair):
    a, b = pair
    if not (isfinite(a) and isfinite(b) and a <= b):
        raise ValueError("expected a bounded interval")
    return a, b


def _clip(poly, a, b, c):
    """Intersect a convex polygon with a*x+b*y+c <= 0."""
    out = []
    u, v = poly[-1]
    last = a*u+b*v+c
    for x, y in poly:
        here = a*x+b*y+c
        if (here <= 0) != (last <= 0):
            t = last/(last-here)
            out.append((u+t*(x-u), v+t*(y-v)))
        if here <= 0:
            out.append((x,y))
        u, v, last = x, y, here
    return out


def _project(curves, readings, gain, offset, sign):
    # x is local coherence fraction. y = 1/gain. Eliminate offset*y
    # by requiring every affine lower bound to lie below every upper.
    left, right = curves[0]["range"]
    size = len(curves[0]["samples"])-1
    step = (right-left)/size
    a, b = 1/gain[1], 1/gain[0]
    intervals = []
    for j in range(size):
        lower, upper = [(0,offset[0],0)], [(0,offset[1],0)]
        for r, (lo,hi) in zip(curves,readings):
            f, g = r["samples"][j:j+2]
            e = sign*r["interpolation_error"]
            lower.append((f-g,lo,-f-e))
            upper.append((f-g,hi,-f+e))
        polygon = [(0,a),(1,a),(1,b),(0,b)]
        for low in lower:
            for high in upper:
                polygon = _clip(polygon, *(l-h for l,h in zip(low,high)))
                if not polygon:
                    break
            if not polygon:
                break
        if polygon:
            coords = [left+(j+t)*step for t,_ in polygon]
            lo, hi = min(coords), max(coords)
            if intervals and intervals[-1][1]>=lo:
                intervals[-1][1] = max(intervals[-1][1],hi)
            else:
                intervals.append([lo,hi])
    return intervals


def angle_intervals(device, observations, *, gain, background, source):
    """Readings are dimensionless ratios. Only the incidence angle varies."""
    if (not isinstance(source,str) or not source.strip() or device.get("task")!="walkoff"
            or "slit_coherence" not in device or "observed_T" in device["slit_coherence"]):
        raise ValueError("use a sourced calibration and a walkoff scan without observations")
    gain, background = _interval(gain), _interval(background)
    if gain[0] <= 0 or not isfinite(1/gain[0]) or not 1 <= len(observations) <= 12:
        raise ValueError("require positive gain and 1 to 12 readings")
    readings = [_interval(row["reading"]) for row in observations]
    if any(not isinstance(row.get("source"),str) or not row["source"].strip()
           or set(row) != {"angle_deg","reading","source"} for row in observations):
        raise ValueError("each observation requires angle_deg, reading and source")
    batch = [dict(device,stack=dict(device["stack"],angle_deg=r["angle_deg"])) for r in observations]
    results = [item["result"] for item in solve(batch)]
    evidence = dict(device=device, observations=observations, gain=gain, background=background,
                    source=source, angular_changes=[r["angular"]["change"] for r in results])
    if any(r["status"]!="sampled" for r in results):
        return dict(evidence,status="unresolved")
    curves = [r["angular"]["slit_coherence"] for r in results]
    outer = _project(curves,readings,gain,background,1)
    inner = _project(curves,readings,gain,background,-1)
    return dict(evidence,status="inconsistent" if not outer else "sampled",
                possible=outer, sufficient=inner, curves=curves)
