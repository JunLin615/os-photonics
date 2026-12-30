"""Check an independent crossed-power ratio against a partial Mueller box."""
from math import isfinite

from .partial_mueller import conversion


def _interval(v):
    if (not isinstance(v,(list,tuple)) or len(v)!=2 or
            not all(type(x) in (float,int) and isfinite(x) for x in v) or
            not 0<=v[0]<=v[1]):
        raise ValueError("expected nonnegative finite ordered interval")
    return v


def compare(*, fit, holdout):
    """Compare one statistic only, dropping absolute return and p/s contrast."""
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
