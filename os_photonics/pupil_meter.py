"""Raw two-port measurements of a stationary core Stokes spectrum."""
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_moments import _inputs,_moment,_report,_rows,_vertices
from .sector_pupil import _interval,_number


def _compare(*,region=None,source,kind,offsets_nm,mixture_axes,knot_fractions,scale_nm,anchor_nm,
            compensation_nm,response_W,frames,risk,stationary,core_only,independent_poisson,
            stable_dark,simultaneous,unsaturated,balanced_gain,fixed_W=0):
    """Predict held shares and test all frames at one common power allocation."""
    if (kind not in ("synthetic","measured") or not 1e-12<=_number(risk)<1 or
            not 2<=len(frames)<=32 or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require kind, family risk and fitted and held counts")
    report = dict(source=source,kind=kind,risk=risk,counts={})
    if not all(x is True for x in (stationary,core_only,independent_poisson,stable_dark,simultaneous,unsaturated,balanced_gain)):
        return dict(report,status="unresolved",reason="unconfirmed meter assumptions")
    fractions,weights = _inputs(offsets_nm,knot_fractions,response_W)
    anchor,scale = _number(anchor_nm),_number(scale_nm)
    z = list(map(_number,offsets_nm))
    if (anchor+min(z)<=0 or max(map(abs,z))>scale or scale<=0 or
            region is None and compensation_nm is not None and not 0<_number(compensation_nm)<=anchor+min(z)):
        raise ValueError("require positive wavelengths and passive compensated efficiencies")
    nodes = [x/scale for x in z]
    def coefficients(row):
        k = row["order"]
        if type(k) is not int or not 0<=k<=(3 if region or compensation_nm is None else 4):
            raise ValueError("use orders 0–3 or up to 4 for ideal compensation")
        item = dict(order=k,component=row["component"],interval=[-1,1])
        def vector(order):
            return next(_rows(offsets_nm,mixture_axes,source=source,scale_nm=scale_nm,
                              limits=[dict(item,order=order)]))[0]
        base = vector(k)
        if region is not None:
            mean,second = [sum(m*_moment(nodes,i,order) for i,m in enumerate(fractions)) for order in (1,2)]
            extra,quad = vector(k+1),vector(k+2)
            def shifted(pair):
                d,c = pair
                return [(x+d*y+c*z)/(1+d*mean+c*second) for x,y,z in zip(base,extra,quad)]
            center = shifted(tuple(sum(col)/len(region) for col in zip(*region)))
            # Normalizing by a positive affine denominator writes every
            # interior vector as a convex combination of vertex vectors.
            pad = max(sum(m*max(abs(c[j]-center[j]) for j in (2*i,2*i+1))
                          for i,m in enumerate(fractions)) for c in map(shifted,region))
            return center,pad
        if compensation_nm is not None:
            return base,F(0)
        # Flat total efficiency gives photon rather than power moments.
        denominator = anchor+scale*sum(m*_moment(nodes,i,1) for i,m in enumerate(fractions))
        return [(anchor*x+scale*y)/denominator for x,y in zip(base,vector(k+1))],F(0)

    seen = set()
    fitted,held = [],[]
    rows = []
    for row in frames:
        key = row["id"]
        dark = _Dark(row["dark"],1,risk/len(frames))
        v,w = _interval(row["visibility"])
        if (not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen or v<=0 or w>1
                or set(row)!={"id","split","T","C","dark","visibility","component","order"}):
            raise ValueError("need unique calibrated pairs, positive visibility and balanced gains")
        seen.update((key,dark.key))
        net = dark.add(row)
        report["counts"][key] = dark.describe()
        values,pad = coefficients(row)
        if net:
            a,b = dark.probability(net)
            possible = [(2*p-1)/factor for p in (a,b) for factor in (v,w)]
            lo,hi = min(possible)-pad,max(possible)+pad
        else:
            lo,hi = F(1),F(-1)
        cut = values,lo,hi
        if row["split"]=="fit":
            fitted.append(cut)
        else:
            held.append((key,cut,v,w,pad))
        rows.append((key,values,net,v,w))

    vertices = _vertices(fractions,fitted)
    if not vertices:
        return dict(report,status="fit_mismatch")
    prediction = _report(source,vertices,fitted,weights,_number(fixed_W))
    def dot(values,point):
        return sum(x*y for x,y in zip(values,point))
    forecasts = []
    for key,(values,_,_),v,w,pad in held:
        shares = [(1+c*dot(values,point))/2 for c in (v,w) for point in vertices]
        forecasts.append(dict(id=key,share=_span([max(F(0),min(shares)-pad*w/2),
                                                  min(F(1),max(shares)+pad*w/2)])))
    joint = _vertices(fractions,fitted+[item[1] for item in held])
    report.update(fit=prediction,holdout=forecasts)
    if region is not None and len(region)>1:
        return dict(report,status="unresolved" if joint else "holdout_mismatch")
    if not joint:
        return dict(report,status="holdout_mismatch")
    point = joint[0]
    replay = {}
    for key,values,net,v,w in rows:
        q = dot(values,point)
        if q:
            low,high = sorted((2*p-1)/q for p in _Dark.probability(net))
            v,w = max(v,low),min(w,high)
        contrast = (v+w)/2
        p = (1+contrast*q)/2
        limits = [(a/r,b/r) for r,(a,b) in zip((p,1-p),net) if r]
        low,high = max(a for a,b in limits),min(b for a,b in limits)
        if low>high or v>w:
            raise ArithmeticError("invalid count witness")
        replay[key] = dict(visibility=str(contrast),share=str(p),brightness=str((low+high)/2))
    return dict(report,status="not_excluded",joint_weights=list(map(str,point)),replay=replay)


def compare(**kwargs):
    """Fit one idealized compensated or flat detector model."""
    return _compare(region=None,**kwargs)


if __name__=="__main__":
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
