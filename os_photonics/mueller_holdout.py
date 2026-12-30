"""Check an independent crossed-power ratio against a partial Mueller box."""
from itertools import product
from math import isfinite

from .partial_mueller import conversion, _project_pairs


def _interval(v):
    if (not isinstance(v,(list,tuple)) or len(v)!=2 or
            not all(type(x) in (float,int) and isfinite(x) for x in v) or
            not 0<=v[0]<=v[1]):
        raise ValueError("expected nonnegative finite ordered interval")
    return v


def _screen(box,p,s,leak,pad):
    """Necessary tests using the individual powers, retaining interval bounds."""
    rows = []
    for wp,ws,pc,px,sc,sx,l in product(s[0],p[0],p[1],p[2],s[1],s[2],leak):
        a,c,d,b = wp*pc,wp*px,ws*sc,ws*sx
        total = a+c+d+b
        if not 0<total<float("inf"):
            return dict(status="unresolved")
        a,b,c,d = (v/total for v in (a,b,c,d))
        A,B,C,D = ((a-l*c)/(1-l),(b-l*d)/(1-l),
                   (c-l*a)/(1-l),(d-l*b)/(1-l))
        rows.append((A,B,C,D,A+C-B-D,A+B-C-D))
    spans = [[min(v)-8*pad,max(v)+8*pad] for v in zip(*rows)]
    report = dict(normalized_ABCD=spans[:4],m12=spans[4],m21=spans[5])
    if any(h<0 or u>1 for u,h in spans[:4]):
        return dict(report,status="incompatible",reason="negative or excess intensity")
    for i in (0,1):
        left,right = spans[4+i]
        if right<box[i][0] or left>box[i][1]:
            return dict(report,status="incompatible",reason=("M12","M21")[i])
    def nearest(u,v,sign):
        values = [x+sign*y for x,y in product(u,v)]
        return max(0.,min(values),-max(values))/2
    # |2 E[A D*]|^2 <= 4 E[|A|^2] E[|D|^2], similarly for B,C.
    for first,last,sign in [(0,3,1),(1,2,-1)]:
        required = (nearest(box[2],box[3],sign)**2+
                    nearest(box[4],box[5],-sign)**2)
        available = 4*spans[first][1]*spans[last][1]
        if required>available+1e-13:
            return dict(report,status="incompatible",reason="AD" if sign==1 else "BC",
                        minimum_squared=required,maximum_squared=available)
    # The same four entries must support both correlations.
    ucap = 2*(spans[0][1]*spans[3][1])**.5
    vcap = 2*(spans[1][1]*spans[2][1])**.5
    pairs = [(box[2],box[3]),(box[4],(-box[5][1],-box[5][0]))]
    lo,hi = 0.,1.
    for _ in range(48):
        t = (lo+hi)/2
        U,V,a,b,L = _project_pairs(pairs,t)
        cap = a*ucap+b*vcap
        if L>cap+1e-13:
            return dict(report,status="incompatible",reason="shared correlations",
                        weight=t,minimum_support=L,maximum_support=cap)
        if U<=ucap and V<=vcap:
            return dict(report,status="not_excluded")
        if U>ucap:
            lo = t
        else:
            hi = t
    return dict(report,status="unresolved")


def compare(*, fit, holdout):
    """Compare the ratio and separately flag inconsistent component powers."""
    if "entry_box" not in fit or not isinstance(holdout.get("source"),str) or not holdout["source"].strip():
        raise ValueError("need entry box and independent analyzer provenance")
    prior = conversion(**fit)
    report = dict(fit=prior,holdout=holdout,status="unresolved")
    if prior["status"]!="compatible":
        return dict(report,reason="six-entry fit unavailable")
    if holdout.get("matched") is not True or holdout.get("saturated") is not False:
        return dict(report,reason="unmatched acquisition or saturation")
    leak = _interval(holdout["leak_over_parallel"])
    if leak[1]>=1:
        return dict(report,reason="analyzer contrast")
    def row(key):
        r = holdout[key]
        return [_interval(r[name]) for name in ("incident_W","co_W","cross_W")]
    p,s = row("p"),row("s")
    if min(p[0][0],s[0][0])<=0:
        return dict(report,reason="incident reference")
    # Weight p by incident_s and s by incident_p. The shared product
    # cancels. A positive linear fractional function on a rectangle
    # has corner extrema, including for independent source drift.
    ratios = []
    for wp in s[0]:
        for ws in p[0]:
            co = [wp*x+ws*y for x,y in zip(p[1],s[1])]
            cross = [wp*x+ws*y for x,y in zip(p[2],s[2])]
            if co[0]+cross[0]<=0 or not isfinite(co[1]+cross[1]):
                return dict(report,reason="unresolved return")
            ratios.extend(cross[k]/(cross[k]+co[1-k]) for k in (0,1))
    values = [(h-l*(1-h))/(1-l) for h in ratios for l in leak]
    if not all(map(isfinite,values)) or 1-leak[1]<1e-8:
        return dict(report,reason="unresolved inversion")
    pad = 1e-14/(1-leak[1])
    low,high = max(0.,min(values)-pad),min(1.,max(values)+pad)
    if low>high:
        return dict(report,status="incompatible",reason="leakage model")
    report.update(cross_power_fraction=[low,high],m22=[1-2*high,1-2*low])
    report["power_screen"] = _screen(fit["entry_box"],p,s,leak,pad)
    a,b = prior["cross_power_fraction"]
    if high<a or low>b:
        return dict(report,status="incompatible",reason="held-out ratio")
    report["intersection"] = [max(a,low),min(b,high)]
    c,d = prior["feasible_fraction"]
    if c+pad<=d-pad and max(values)>=c+pad and min(values)<=d-pad:
        return dict(report,status="ratio_overlap")
    return dict(report,reason="boundary or outer bounds only")


if __name__=="__main__":
    import json
    import sys
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
