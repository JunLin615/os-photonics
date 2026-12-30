"""Two-site calorimetry with interval calibration and uncollected power."""
from math import isfinite


def infer(*, source, missing_W, readings, holdout=()):
    """Infer constant absorbed watts at the specimen and the mount."""
    if not isinstance(source,str) or not source.strip():
        raise ValueError("expected optical and timing provenance")
    def interval(v):
        a,b = v
        if not (0<=a<=b and isfinite(b)):
            raise ValueError("expected finite nonnegative interval")
        return a,b
    def response(row):
        if not (isinstance(row["source"],str) and row["source"].strip() and
                isfinite(row["time_s"]) and row["time_s"]>0):
            raise ValueError("expected sourced elapsed seconds")
        return [interval(row[k]) for k in ("specimen_K_W","mount_K_W")]
    if not 1<=len(readings)<=32 or len(holdout)>32:
        raise ValueError("expected 1..32 readings and up to 32 held responses")
    lo,hi = interval(missing_W)
    # x,y >= 0, x+y <= hi. The lower bound on missing power imposes
    # no heat floor because a third, unobserved path may carry light.
    vertices = [(0.,0.),(hi,0.),(0.,hi)]
    def clip(a,b,c):
        if not vertices:
            return
        out = []
        for p,q in zip(vertices,vertices[1:]+vertices[:1]):
            u,v = (a*x+b*y-c for x,y in (p,q))
            if not isfinite(u) or not isfinite(v) or not isfinite(u-v):
                raise ValueError("unresolved power scale")
            if u<=0:
                out.append(p)
            if (u<0<v) or (u>0>v):
                t = u/(u-v)
                out.append(tuple((1-t)*x+t*y for x,y in zip(p,q)))
        vertices[:] = out
    for row in readings:
        (a,b),(c,d) = response(row)
        if row.get("saturated") is not False:
            return dict(status="unresolved",reason="unknown_or_saturated")
        u,v = row["rise_K"]
        if not (isfinite(u) and isfinite(v) and u<=v):
            raise ValueError("expected bounded temperature rise")
        clip(a,c,v)
        clip(-b,-d,-u)
    if not vertices:
        return dict(status="inconsistent",source=source)
    def span(a,b,c,d):
        return [min(a*x+b*y for x,y in vertices),max(c*x+d*y for x,y in vertices)]
    total = span(1,1,1,1)
    forecasts = []
    for row in holdout:
        (a,b),(c,d) = response(row)
        forecasts.append(dict(response=row,predicted_K=span(a,c,b,d)))
    return dict(status="compatible",source=source,missing_W=missing_W,readings=readings,
                vertices_W=vertices,specimen_W=span(1,0,1,0),mount_W=span(0,1,0,1),
                unassigned_W=[max(0.,lo-total[1]),max(0.,hi-total[0])],holdout=forecasts)
