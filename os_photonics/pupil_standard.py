"""Paired reference lines constrain one common spectral quadratic response."""
from fractions import Fraction as F
import json
import sys

from .analyzer_counts import _vertices
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_meter import _compare
from .pupil_tail import Scale
from .sector_pupil import _interval,_number


def _calibrate(*,source,kind,frames,risk,slope,amplitude,independent,stable_response,
               stable_dark,simultaneous,unsaturated,independent_poisson,power_monitor,curvature=(0,0)):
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
    # Coordinates A, B=A*d, C=A*c. Ratio A+x*B+x²*C.
    def plane(r,s,h,t=0):
        return F(r),F(s),F(t),F(h)
    l,h = _interval(curvature)
    cuts = [plane(-1,0,-a),plane(1,0,b),plane(u,-1,0),plane(-v,1,0),
            plane(l,0,0,-1),plane(-h,0,0,1)]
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
            terms = [plane(p-1,(p-1)*x,-p,(p-1)*x*x),plane(1-q,(1-q)*x,q,(1-q)*x*x)]
        else:
            terms = [plane(0,0,-1)]
        if row["split"]=="fit":
            cuts.extend(terms)
        else:
            held.append((key,x,terms))
    fit = _vertices(cuts)
    if not fit:
        return dict(report,status="fit_mismatch"),[],[]
    both = cuts+[plane for _,_,terms in held for plane in terms]
    joint = _vertices(both)
    predictions = [dict(id=key,ratio=_span([a+x*b+x*x*c for a,b,c in fit])) for key,x,_ in held]
    report.update(status="not_excluded" if joint else "holdout_mismatch",holdout=predictions)
    for i,name in enumerate(("slope","curvature"),1):
        report["fit_"+name] = _span([r[i]/r[0] for r in fit])
        report["joint_"+name] = _span([r[i]/r[0] for r in joint]) if joint else []
    for name,points in (("fit",fit),("joint",joint)):
        report[name+"_vertices"] = [[str(a),str(b/a),str(c/a)] for a,b,c in points]
    return report,cuts,both


def _minimum(a,b,c):
    values = [a+b+c,a-b+c]
    if c>0 and abs(b)<2*c:
        values.append(a-b*b/(4*c))
    return min(values)


def _panels(cuts,both,n):
    points = _vertices(cuts)
    def edges(i):
        values = [p[i]/p[0] for p in points]
        a,b = min(values),max(values)
        if a==b:
            return [(a,b)]
        z = [a+(b-a)*k/n for k in range(n+1)]
        return list(zip(z,z[1:]))
    slopes,curvatures = edges(1),edges(2)
    for l,h in slopes:
        for u,v in curvatures:
            extra = [(l,F(-1),F(0),F(0)),(-h,F(1),F(0),F(0)),
                     (u,F(0),F(-1),F(0)),(-v,F(0),F(1),F(0))]
            region = sorted({(b/a,c/a) for a,b,c in _vertices(cuts+extra)})
            if region:
                joint = both+extra
                joint_vertices = _vertices(joint)
                trial = _trial(joint_vertices,joint) if joint_vertices else None
                yield region,trial


def _trial(points,planes):
    # Averaging unrelated vertex denominators can create thousands of
    # digits after the subsequent power solve. Use a short interior
    # decimal when exact substitution satisfies every inequality.
    center = [sum(col)/len(points) for col in zip(*points)]
    for places in (12,24,48):
        point = [round(x,places) for x in center]
        if all(sum(x*y for x,y in zip(point,row[:3]))<=row[3] for row in planes):
            return point
    # Lower-dimensional faces may contain no finite decimal point.
    return min(points,key=lambda p:sum(x.denominator.bit_length() for x in p))


def _solve(*,calibration,meter,panels=1,collect=None,tail_standard=None,joint_extrema=False):
    """Propagate fit-only response bounds, require joint calibration and meter witness."""
    if type(joint_extrema) is not bool:
        raise ValueError("joint_extrema must be boolean")
    risk = _number(calibration["risk"])+_number(meter["risk"])
    if meter.get("outside") is not None:
        risk += _number(meter["outside"]["guard_risk"])
    tail = None
    if tail_standard is not None:
        if meter.get("outside") is None or tail_standard["kind"]!=meter["kind"]:
            raise ValueError("require outside power and matching standard provenance")
        risk += _number(tail_standard["risk"])
        tail = Scale(**tail_standard)
    if type(panels) is not int or panels<1 or risk>=1 or calibration["kind"]!=meter["kind"]:
        raise ValueError("require positive subdivision count, matching kind and combined risk below one")
    anchor,scale,factor = map(_number,(meter["anchor_nm"],meter["scale_nm"],meter["compensation_nm"]))
    for d in _interval(calibration["slope"]):
        for c in _interval(calibration.get("curvature",[0,0])):
            if (factor<=0 or _minimum(1,d,c)<=0 or
                    _minimum(anchor-factor,scale-factor*d,-factor*c)<0):
                raise ValueError("require passive positive efficiency on the full reference band")
    audit,cuts,both = _calibrate(**calibration)
    report = dict(calibration=audit,combined_risk=_span([risk])[1],panels=panels)
    if tail:
        report["tail_standard"] = tail.report
        if not tail.fit:
            return dict(report,status=tail.report["status"])
    if not cuts:
        return dict(report,status=audit["status"])
    fits = []
    witness = None
    possible = False
    for region,trial in _panels(cuts,both,panels):
        result = _compare(**meter,region=region,collect=collect,tail=tail)
        if result["status"]=="fit_mismatch":
            continue
        if "fit" not in result:
            return dict(report,status="unresolved",reason=result["reason"])
        fits.append(result)
        if not trial or result["status"]=="holdout_mismatch":
            continue
        possible = True
        if witness is None:
            amplitude,b,c = trial
            d,c = b/amplitude,c/amplitude
            fixed = _compare(**meter,region=[(d,c)],tail=tail,extrema=joint_extrema)
            if fixed["status"]=="not_excluded":
                witness = dict(slope=str(d),curvature=str(c),amplitude=str(amplitude),
                               powers=fixed["joint_weights"],replay=fixed["replay"])
                if joint_extrema:
                    report["joint_at_witness"] = fixed["joint_extrema"]
                if tail:
                    witness["tail_scale"] = fixed["tail_scale"]
    if not fits:
        return dict(report,status="fit_mismatch")
    residual = None if collect is not None else [min(r["fit"]["residual_W"][0] for r in fits),max(r["fit"]["residual_W"][1] for r in fits)]
    holds = [dict(id=rows[0]["id"],share=[min(r["share"][0] for r in rows),max(r["share"][1] for r in rows)])
             for rows in zip(*(result["holdout"] for result in fits))]
    if "knot_bounds" in fits[0]:
        report["knot_bounds"] = [[min(p[0] for p in group),max(p[1] for p in group)]
                                 for group in zip(*(r["knot_bounds"] for r in fits))]
    if "guard_holdout" in fits[0]:
        report["guard"] = fits[0]["guard"]
        report["guard_holdout"] = [
            dict(id=rows[0]["id"],ratio=[min(row["ratio"][0] for row in rows),max(row["ratio"][1] for row in rows)])
            for rows in zip(*(r["guard_holdout"] for r in fits))]
        report["outside_bounds"] = [[min(p[0] for p in group),max(p[1] for p in group)]
                                    for group in zip(*(r["outside_bounds"] for r in fits))]
    status = "not_excluded" if collect is not None else "above" if residual[0]>0 else "below" if residual[1]<0 else "unresolved"
    if not witness:
        status = "unresolved" if possible else "holdout_mismatch"
    return dict(report,status=status,residual_W=residual,holdout=holds,witness=witness,counts=fits[0]["counts"])


def solve(*,calibration,meter,panels=1,tail_standard=None,joint_extrema=False):
    """Calibrated meter for an externally supplied signed linear response."""
    return _solve(calibration=calibration,meter=meter,panels=panels,tail_standard=tail_standard,
                  joint_extrema=joint_extrema)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
