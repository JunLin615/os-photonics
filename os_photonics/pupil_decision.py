"""Plan a share measurement against all fitted mixtures admitting an adverse sign."""
from fractions import Fraction as F
import json
import math
import sys

from .pupil_budget import _span
from .sector_pupil import _interval, _number


def _support(points):
    # Lower convex chain in homogeneous (signed residual, T, T+C).
    # Minimize normalized T on the part left of residual zero.
    ordered = sorted(points,key=lambda p:(F(p[0],p[2]),F(p[1],p[2])))
    hull = []
    for x,y,z in ordered:
        if hull and x*hull[-1][2]==z*hull[-1][0]:
            continue
        while len(hull)>=2:
            a,b,c = hull[-2]
            d,e,f = hull[-1]
            if a*(e*z-f*y)-b*(d*z-f*x)+c*(d*y-e*x)>0:
                break
            hull.pop()
        hull.append((x,y,z))
    values = [F(y,z) for x,y,z in hull if x<=0]
    for (a,b,c),(d,e,f) in zip(hull,hull[1:]):
        if a<0<d:
            values.append(F(d*b-a*e,d*c-a*f))
    return min(values)


def _prepare(result, adverse):
    if adverse not in ("nonpositive","nonnegative"):
        raise ValueError("choose the sign to challenge")
    index = int(adverse=="nonnegative")
    vertices = result["spectrum"]["fit_vertices"]
    residuals = result["vertex_residual_W"]
    if not vertices or len(vertices)!=len(residuals):
        raise ValueError("require paired power vertices and residual bounds")
    rows = []
    for vertex,interval in zip(vertices,residuals):
        weights = list(map(F,vertex))
        if len(weights)!=len(vertices[0]) or min(weights)<0 or sum(weights)!=1:
            raise ValueError("invalid incident fractions")
        value = _interval(interval)[index]*(1-2*index)
        multiple = math.lcm(value.denominator,*(x.denominator for x in weights))
        rows.append((int(value*multiple),[int(x*multiple) for x in weights]))
    return rows


def _predict(rows, T, C):
    if len(T)!=len(C) or len(T)!=len(rows[0][1]):
        raise ValueError("provide calibrated T and C intervals for each component")
    t0,t1 = zip(*map(_interval,T))
    c0,c1 = zip(*map(_interval,C))
    if min(t0+c0)<0 or any(not a+b for a,b in zip(t0,c0)):
        raise ValueError("require nonnegative responses and positive totals")

    def lower(left,right):
        multiple = math.lcm(*(v.denominator for v in left+right))
        signal = [int(v*multiple) for v in left]
        total = [int((a+b)*multiple) for a,b in zip(left,right)]
        def dot(a,b):
            return sum(x*y for x,y in zip(a,b))
        return _support([(r,dot(w,signal),dot(w,total)) for r,w in rows])
    return _span([lower(t0,c1),1-lower(c0,t1)])


def rank(*, result, adverse, candidates):
    """Return outer shares and nominal distances for fixed, prospective paired settings."""
    if result.get("status") not in ("unresolved","above","below") or result.get("spectrum",{}).get("status")!="not_excluded":
        return dict(status="unresolved",reason="require a compatible optical fit")
    rows = _prepare(result,adverse)
    if all(r>0 for r,_ in rows):
        return dict(status="already_excluded",adverse=adverse)
    if not candidates or len(set(row["id"] for row in candidates))!=len(candidates):
        raise ValueError("identify each candidate once")
    trials = []
    for case in candidates:
        target = _number(case["nominal"])
        if not 0<=target<=1:
            raise ValueError("expected a nominal fraction")
        a,b = _predict(rows,case["T"],case["C"])
        gap = max(_number(a)-target,target-_number(b))
        trials.append(dict(id=case["id"],adverse_share=[a,b],nominal=case["nominal"],gap=_span([gap])[0]))
    best = max(trials,key=lambda row:row["gap"])
    return dict(adverse=adverse,status="separated" if best["gap"]>0 else "unresolved",best=best,trials=trials)


if __name__=="__main__":
    print(json.dumps(rank(**json.load(sys.stdin)),allow_nan=False))
