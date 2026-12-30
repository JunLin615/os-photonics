"""Offline calibration of phase, positive gain and offset for two-color gates."""
from math import acos, atan2, hypot, isfinite, pi, tau
import json
import sys


def _interval(x):
    if not (len(x)==2 and all(isfinite(v) for v in x) and x[0]<=x[1]):
        raise ValueError("expected a closed interval")
    return tuple(x)


def _clip(arcs,a,b,c):
    """Intersect with a + b cos(delta) + c sin(delta) <= 0."""
    r = hypot(b,c)
    if not isfinite(abs(a)+r):
        raise ValueError("ill-conditioned phase constraint")
    if a<=-r:
        return arcs
    if a>r:
        return []
    mid = atan2(-c,-b)
    angle = acos(a/r)
    parts = []
    for l,h in arcs:
        for center in (mid-tau,mid,mid+tau):
            x,y = max(l,center-angle),min(h,center+angle)
            if x<=y:
                parts.append((x,y))
    return parts


def _regions(rows,gain):
    # One common offset exists if all translated intervals overlap.
    # Dividing by positive gain yields affine lower and upper bounds on
    # reciprocal gain. Keep products scaled instead of dividing by gaps.
    lower = [((1/gain[1],0.,0.),1.)]
    upper = [((1/gain[0],0.,0.),1.)]
    arcs = [(-pi,pi)]
    for f,(_,hi) in rows:
        for h,(lo,_) in rows:
            if hi is None or lo is None:
                continue
            v = tuple(x-y for x,y in zip(f,h))
            d = hi-lo
            if d>0:
                lower.append((v,d))
            elif d<0:
                upper.append((tuple(-x for x in v),-d))
            else:
                arcs = _clip(arcs,*v)
    for f,d in lower:
        for h,e in upper:
            v = [x*e-y*d for x,y in zip(f,h)]
            pad = 1e-13*sum(abs(x*e)+abs(y*d) for x,y in zip(f,h))
            arcs = _clip(arcs,v[0]-pad,*v[1:])
            if not arcs:
                return []
    return arcs


def infer(*,source,clock,gain,offset_J,fit,holdout=()):
    """Infer a common additive second-line phase from signed gate energies."""
    gain = _interval(gain)
    offset_J = _interval(offset_J)
    if (not all(isinstance(x,str) and x.strip() for x in (source,clock)) or
            gain[0]<=0 or not 1<=len(fit)<=6 or len(holdout)>4):
        raise ValueError("need source, common phase clock, positive gain and bounded gate counts")
    names = set()
    for row in [*fit,*holdout]:
        if (not isinstance(row.get("id"),str) or not row["id"].strip() or row["id"] in names or
                len(row["coefficients_J"])!=3 or not all(isfinite(x) for x in row["coefficients_J"])):
            raise ValueError("expected distinct gates and three finite coefficients in joules")
        names.add(row["id"])
        if "reading_J" in row:
            _interval(row["reading_J"])
            if row in fit and row.get("saturated") is not False:
                return dict(status="unresolved",reason="saturation",id=row["id"])
    if any("reading_J" not in r for r in fit):
        raise ValueError("missing fit reading")
    scale = max(abs(x) for r in fit for x in [*r["coefficients_J"],*r["reading_J"],*offset_J])
    if not scale:
        scale = 1.
    def coefficients(r):
        return tuple(v/scale for v in r["coefficients_J"])
    def scaled(pair):
        return pair[0]/scale-1e-13,pair[1]/scale+1e-13
    rows = [((0.,0.,0.),scaled(offset_J))]
    rows.extend((coefficients(r),scaled(r["reading_J"])) for r in fit)
    arcs = _regions(rows,gain)
    if not arcs:
        return dict(status="inconsistent",source=source,clock=clock)
    predictions = []
    joint = list(rows)
    for row in holdout:
        f = coefficients(row)
        radius = sum(abs(x) for x in f)*gain[1]+max(map(abs,offset_J))/scale+1
        limits = []
        for high in (False,True):
            a,b = -radius,radius
            for _ in range(46):
                test = (a+b)/2
                interval = (test,None) if high else (None,test)
                feasible = bool(_regions(rows+[(f,interval)],gain))
                if feasible==high:
                    a = test
                else:
                    b = test
            limits.append((b if high else a)*scale)
        prediction = dict(id=row["id"],reading_J=limits)
        if "reading_J" in row:
            l,h = row["reading_J"]
            if row.get("saturated") is False:
                observation = (f,scaled((l,h)))
                prediction["compatible"] = bool(_regions(rows+[observation],gain))
                joint.append(observation)
            else:
                prediction["reason"] = "saturation"
        predictions.append(prediction)
    return dict(status="fit_compatible",source=source,clock=clock,phase_rad=arcs,
                guard_J=scale*1e-13,holdout=predictions,
                joint_compatible=bool(_regions(joint,gain)) if holdout and len(joint)==len(rows)+len(holdout) else None)


if __name__=="__main__":
    print(json.dumps(infer(**json.load(sys.stdin)),allow_nan=False))
