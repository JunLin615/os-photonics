"""Paired reference lines constrain one common spectral response slope."""
from fractions import Fraction as F
import json
import sys

from .analyzer_counts import _vertices
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_meter import _compare
from .sector_pupil import _interval,_number


def _calibrate(*,source,kind,frames,risk,slope,amplitude,independent,stable_response,
               stable_dark,simultaneous,unsaturated,independent_poisson,power_monitor):
    a,b = _interval(amplitude)
    u,v = _interval(slope)
    if (kind not in ("synthetic","measured") or not isinstance(source,str) or not source.strip()
            or not 1e-12<=_number(risk)<1 or not 2<=len(frames)<=32 or a<=0 or u<=-1 or v>=1
            or {row["split"] for row in frames}!={"fit","holdout"}):
        raise ValueError("declare a positive amplitude, |slope|<1, provenance, risk and fit/held data")
    report = dict(source=source,kind=kind,risk=risk,counts={})
    if not all(flag is True for flag in (independent,stable_response,stable_dark,simultaneous,
                                         unsaturated,independent_poisson,power_monitor)):
        return dict(report,status="unresolved",reason="calibration assumptions"),[],[]
    # Coordinates A, B=A*d, 0. Standard signals have ratio A+x*B.
    def plane(r,s,h):
        return F(r),F(s),F(0),F(h)
    cuts = [plane(-1,0,-a),plane(1,0,b),plane(u,-1,0),plane(-v,1,0),
            (F(0),F(0),F(1),F(0)),(F(0),F(0),F(-1),F(0))]
    seen = set()
    held = []
    for row in frames:
        key = row["id"]
        x = _number(row["x"])
        dark = _Dark(row["dark"],1,risk/len(frames))
        if (abs(x)>1 or not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen
                or set(row)!={"id","split","x","T","C","dark"}):
            raise ValueError("supply distinct standard and dark pairs with |x|<=1")
        seen.update((key,dark.key))
        net = dark.add(row)
        report["counts"][key] = dark.describe()
        if net:
            p,q = dark.probability(net)
            terms = [plane(p-1,(p-1)*x,-p),plane(1-q,(1-q)*x,q)]
        else:
            terms = [plane(0,0,-1)]
        if row["split"]=="fit":
            cuts.extend(terms)
        else:
            held.append((key,x,terms))
    fit = _vertices(cuts)
    if not fit:
        return dict(report,status="fit_mismatch"),[],[]
    joint = _vertices(cuts+[plane for _,_,terms in held for plane in terms])
    predictions = [dict(id=key,ratio=_span([a+x*b for a,b,_ in fit])) for key,x,_ in held]
    def bounds(points):
        values = [b/a for a,b,_ in points]
        return min(values),max(values)
    report.update(status="not_excluded" if joint else "holdout_mismatch",holdout=predictions,
                  fit_slope=_span(bounds(fit)),joint_slope=_span(bounds(joint)) if joint else [])
    return report,bounds(fit),joint


def _trial(points,lo,hi):
    if not points:
        return None
    left,right = min(points,key=lambda r:r[1]/r[0]),max(points,key=lambda r:r[1]/r[0])
    x,y = max(lo,left[1]/left[0]),min(hi,right[1]/right[0])
    if x>y:
        return None
    d = (x+y)/2
    a,b,_ = left
    c,e,_ = right
    # Intersect the segment with B=d A.
    t = (a*d-b)/(e-b-d*(c-a)) if b/a!=e/c else F(0)
    return d,a+t*(c-a)


def solve(*,calibration,meter,panels=1):
    """Propagate fit-only slope bounds, require joint calibration and meter witness."""
    risk = _number(calibration["risk"])+_number(meter["risk"])
    if type(panels) is not int or panels<1 or risk>=1 or calibration["kind"]!=meter["kind"]:
        raise ValueError("require positive subdivision count, matching kind and combined risk below one")
    anchor,scale,factor = map(_number,(meter["anchor_nm"],meter["scale_nm"],meter["compensation_nm"]))
    if factor<=0 or any(factor*(1+d*x)>anchor+scale*x for d in _interval(calibration["slope"]) for x in (-1,1)):
        raise ValueError("require passive efficiency on the full reference band")
    audit,interval,joint = _calibrate(**calibration)
    report = dict(calibration=audit,combined_risk=_span([risk])[1],panels=panels)
    if not interval:
        return dict(report,status=audit["status"])
    a,b = interval
    edges = [a+(b-a)*i/panels for i in range(panels+1)]
    fits = []
    witness = None
    possible = False
    for lo,hi in zip(edges,edges[1:]):
        result = _compare(**meter,slope=(lo,hi))
        if result["status"]=="fit_mismatch":
            continue
        if "fit" not in result:
            return dict(report,status="unresolved",reason=result["reason"])
        fits.append(result)
        trial = _trial(joint,lo,hi)
        if not trial or result["status"]=="holdout_mismatch":
            continue
        possible = True
        if witness is None:
            d,amplitude = trial
            fixed = _compare(**meter,slope=(d,d))
            if fixed["status"]=="not_excluded":
                witness = dict(slope=str(d),amplitude=str(amplitude),
                               powers=fixed["joint_weights"],replay=fixed["replay"])
    if not fits:
        return dict(report,status="fit_mismatch")
    residual = [min(r["fit"]["residual_W"][0] for r in fits),max(r["fit"]["residual_W"][1] for r in fits)]
    holds = [dict(id=rows[0]["id"],share=[min(r["share"][0] for r in rows),max(r["share"][1] for r in rows)])
             for rows in zip(*(result["holdout"] for result in fits))]
    status = "above" if residual[0]>0 else "below" if residual[1]<0 else "unresolved"
    if not witness:
        status = "unresolved" if possible else "holdout_mismatch"
    return dict(report,status=status,residual_W=residual,holdout=holds,witness=witness,counts=fits[0]["counts"])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
