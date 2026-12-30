"""Read a matched spectral difference through a paired optical swap."""
from fractions import Fraction as F
from math import isqrt
import json
import sys
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .sector_pupil import _interval,_number


def _root(x):
    # Enclose a positive square root by adjacent decimal rationals.
    unit = 10**30
    floor = isqrt(x.numerator*unit**2//x.denominator)
    return F(floor,unit),F(floor+1,unit)


def _box(rows,gain,maximum):
    # Coordinates x=g*u and y=g/u, where u is the ideal port odds.
    bounds = {1:[], -1:[]}
    for _,sign,(a,b),(l,h),_ in rows:
        bounds[sign].append((a/h,b/l))
    (a,b),(c,d) = [(max(p for p,q in pairs),min(q for p,q in pairs))
                   for pairs in bounds.values()]
    lo,hi = (x*x for x in gain)
    if a>b or c>d or a*c>hi or b*d<lo:
        return None
    # Intersect the positive rectangle with lo <= x*y <= hi.
    # Opposite corners of this tightened box are both attainable.
    a,b,c,d = max(a,lo/d),min(b,hi/c),max(c,lo/b),min(d,hi/a)
    endpoints = [(a,d),(b,c)]
    if maximum<1:
        # Enforce |normalized difference| <= visibility. At a clipped
        # odds endpoint u choose one feasible gain and reconstruct x,y.
        m = (1-maximum)/(1+maximum)
        if a/d>1/m**2 or b/c<m**2:
            return None
        for i,u in enumerate((m,1/m)):
            if (i==0 and a/d<u*u) or (i==1 and b/c>u*u):
                g = max(gain[0],a/u,c*u)
                endpoints[i] = g*u,g/u
        a,b,c,d = (max(a,gain[0]*m,c*m*m),min(b,gain[1]/m,d/m**2),
                   max(c,gain[0]*m,a*m*m),min(d,gain[1]/m,b/m**2))
    return ((a,b),(c,d)),endpoints


def _power(endpoints,visibility,total,scale,error):
    (a,d),(b,c) = endpoints
    u,v = _root(a/d)[0],_root(b/c)[1]
    values = [max(F(-1),min(F(1),(z-1)/(z+1)/k))*t/scale
              for z in (u,v) for t in total for k in visibility]
    return _span([min(values)-error,max(values)+error])


def _trace(rows,x,y):
    replay = {}
    for key,sign,(a,b),(lo,hi),((p,q),(r,s)) in rows:
        base = x if sign==1 else y
        drift = (max(lo,a/base)+min(hi,b/base))/2
        odds = base*drift
        lower,upper = max(r,p/odds),min(s,q/odds)
        if lower>upper or not lo<=drift<=hi:
            raise ArithmeticError("failed to replay swap")
        replay[key] = dict(drift=str(drift),ratio=str(odds),reference=str((lower+upper)/2))
    return dict(gain_squared=str(x*y),odds_squared=str(x/y),replay=replay)


def solve(*,source,kind,frames,risk,gain_ratio,visibility,photon_total,
          scale_per_W,error_W,stationary,symmetric_swap,independent_poisson,
          stable_dark,simultaneous,unsaturated):
    """Infer a power interval from a matched response at fixed illumination."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(risk)<1 or not 4<=len(frames)<=32):
        raise ValueError("give source, kind, risk and 4–32 paired readings")
    report = dict(source=source,kind=kind,risk=risk,counts={})
    if not all(flag is True for flag in (stationary,symmetric_swap,independent_poisson,
                                         stable_dark,simultaneous,unsaturated)):
        return dict(report,status="unresolved",reason="confirm acquisition and optical swap")
    gain,vis,total = map(_interval,(gain_ratio,visibility,photon_total))
    scale = F(scale_per_W) if isinstance(scale_per_W,str) else _number(scale_per_W)
    error = _number(error_W)
    if min(gain[0],vis[0],total[0],scale)<=0 or vis[1]>1 or error<0:
        raise ValueError("require positive calibration, visibility at most one and nonnegative error")
    seen = set()
    groups = {"fit":[],"holdout":[]}
    for row in frames:
        key,split,sign = row["id"],row["split"],row["sign"]
        dark = _Dark(row["dark"],1,risk/len(frames))
        drift = _interval(row["drift"])
        if (not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen
                or type(sign) is not int or sign not in (-1,1) or split not in groups or
                drift[0]<=0 or set(row)!={"id","split","sign","T","C","dark","drift"}):
            raise ValueError("give unique paired frames, swap signs and positive relative gains")
        seen.update((key,dark.key))
        net = dark.add(row)
        report["counts"][key] = dark.describe()
        if net is None or min(net[0][0],net[1][0])<=0:
            return dict(report,status="unresolved",reason="need strictly positive net intervals")
        (a,b),(c,d) = net
        groups[split].append((key,sign,(a/d,b/c),drift,net))
    fit,held = groups["fit"],groups["holdout"]
    if any({row[1] for row in group}!={1,-1} for group in (fit,held)):
        raise ValueError("use both swap directions for fitting and testing")
    fitted = _box(fit,gain,vis[1])
    if not fitted:
        return dict(report,status="fit_mismatch")
    box,endpoints = fitted
    predictions = []
    for key,sign,_,(l,h),_ in held:
        a,b = box[0 if sign==1 else 1]
        predictions.append(dict(id=key,share=_span([a*l/(1+a*l),b*h/(1+b*h)])))
    interval = _power(endpoints,vis,total,scale,error)
    report.update(residual_W=interval,holdout=predictions)
    joint = _box(fit+held,gain,vis[1])
    if not joint:
        return dict(report,status="holdout_mismatch")
    status = "above" if interval[0]>0 else "below" if interval[1]<0 else "unresolved"
    return dict(report,status=status,joint_odds_endpoints=[_trace(fit+held,x,y) for x,y in joint[1]])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
