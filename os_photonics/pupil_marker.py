"""Independent blocked two-port tracking of one narrow wavelength marker."""
from fractions import Fraction
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_center import solve as _center
from .pupil_line import Mixture, Profile
from .sector_pupil import _interval, _number


def _union(intervals):
    merged = []
    for a,b in sorted(intervals):
        if a>b:
            continue
        if merged and a<=merged[-1][1]:
            merged[-1] = merged[-1][0],max(b,merged[-1][1])
        else:
            merged.append((a,b))
    return merged


def _intersect(left,right):
    return _union((max(a,x),min(b,y)) for a,b in left for x,y in right)


def _segments(table,domain):
    samples = []
    for wl,t,c in table:
        x = _number(wl)
        a,b = _interval(t)
        d,e = _interval(c)
        if (x<=0 or samples and x<=samples[-1][0] or min(a,d)<0 or a+d<=0 or b+e>1):
            raise ValueError("use increasing wavelengths and passive positive total efficiencies")
        samples.append((x,(a,e,b,d)))
    if len(samples)<2 or samples[0][0]>domain[0] or samples[-1][0]<domain[1]:
        raise ValueError("calibrate across all marker wavelengths")
    return list(zip(samples,samples[1:]))


def _admitted(segments,limits,gain):
    if limits is None:
        return []
    g,h = gain
    a,b = limits
    # Test the minimum possible T share against b and maximum against a.
    def residuals(t0,c1,t1,c0):
        return ((1-b)*g*t0-b*c1,a*c0-(1-a)*h*t1)
    intervals = []
    for (x,left),(y,right) in segments:
        lo,hi = x,y
        for u,v in zip(residuals(*left),residuals(*right)):
            if min(u,v)>0:
                break
            if u>0:
                lo = max(lo,x+(y-x)*u/(u-v))
            if v>0:
                hi = min(hi,x+(y-x)*u/(u-v))
        else:
            intervals.append((lo,hi))
    return _union(intervals)


def _prediction(segments,support):
    values = []
    for (x,left),(y,right) in segments:
        for lo,hi in _intersect([(x,y)],support):
            for wl in (lo,hi):
                t0,c1,t1,c0 = [(a*(y-wl)+b*(wl-x))/(y-x) for a,b in zip(left,right)]
                values.extend((t0/(t0+c1),t1/(t1+c0)))
    return _span(values)


def _fit(*,source,kind,marker_nm,frames,risk,stationary_line,independent_poisson,
         simultaneous,unsaturated,stable_dark,profile=None,mixture=None):
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(risk)<1 or not 2<=len(frames)<=32
            or {x["split"] for x in frames}!={"fit","holdout"}):
        raise ValueError("require provenance, family risk and fixed fit and held pairs")
    domain = _interval(marker_nm)
    if domain[0]<=0:
        raise ValueError("use positive marker wavelength")
    report = dict(source=source,kind=kind,risk=risk,marker_nm=marker_nm)
    if not all(flag is True for flag in (stationary_line,independent_poisson,simultaneous,unsaturated,stable_dark)):
        return dict(report,status="unresolved",reason="marker assumptions"),[],[],[]
    shape = Profile(**profile,domain=domain) if profile is not None else None
    if shape:
        report["profile"] = profile
    family = None
    fitted,all_rows = [],[]
    if mixture is not None:
        if shape:
            raise ValueError("specify only one marker model")
        family = Mixture(**mixture,domain=domain)
        report["mixture"] = mixture
    fit = inner = [domain]
    held,seen,counts = [],set(),{}
    for row in frames:
        key = row["id"]
        gain = _interval(row["gain_ratio"])
        blocked = _Dark(row["dark"],1,risk/len(frames))
        if (gain[0]<=0 or not isinstance(key,str) or not key.strip() or key in seen or blocked.key in seen
                or set(row)!={"id","split","T","C","dark","gain_ratio","table"}):
            raise ValueError("provide distinct IDs, positive gain and raw calibrated pairs")
        seen.update((key,blocked.key))
        net = blocked.add(row)
        counts[key] = blocked.describe()
        table = row["table"]
        segments = _segments(table,(family or shape).support if family or shape else domain)
        limits = blocked.probability(net) if net else None
        if family:
            all_rows.append((table,limits,gain))
            if row["split"]=="fit":
                fitted.append(all_rows[-1])
            else:
                held.append((key,table))
            continue
        if shape:
            support,inside = shape.admitted(table,domain,limits,gain)
        else:
            support = inside = _admitted(segments,limits,gain)
        if row["split"]=="fit":
            fit = _intersect(fit,support)
            inner = _intersect(inner,inside)
        else:
            held.append((key,segments,table,support,inside))
    report["counts"] = counts
    if family:
        boxes,inside = family.boxes(domain,fitted)
        fit = _union((x,y) for x,y,_,_ in boxes)
        if fit:
            both,certain = family.boxes(domain,all_rows)
            joint = _intersect(fit,[(x,y) for x,y,_,_ in both])
            inner = _union((x,y) for x,y,_,_ in certain)
            report.update(inner_fit_nm=_strings(_union((x,y) for x,y,_,_ in inside)),
                          inner_joint_nm=_strings(inner),
                          joint_boxes=[[str(v) for v in box] for box in certain],
                          fit_boxes=[[str(v) for v in box] for box in boxes],
                          fit_fraction=_span([v for box in boxes for v in box[2:]]),
                          holdout=[dict(id=k,share=family.prediction(t,boxes)) for k,t in held],
                          fit_nm=list(map(_span,fit)),joint_nm=list(map(_span,joint)),
                          status="not_excluded" if inner else "unresolved" if joint else "holdout_mismatch")
            return report,fit,joint,inner
    if not fit:
        return dict(report,status="fit_mismatch"),[],[],[]
    joint = fit
    predictions = []
    if shape:
        report["inner_fit_nm"] = _strings(inner)
    for key,segments,table,support,inside in held:
        share = shape.prediction(table,fit) if shape else _prediction(segments,fit)
        predictions.append(dict(id=key,share=share))
        joint = _intersect(joint,support)
        inner = _intersect(inner,inside)
    if shape:
        report["inner_joint_nm"] = _strings(inner)
    status = "not_excluded" if inner else "unresolved" if joint else "holdout_mismatch"
    report.update(status=status,fit_nm=list(map(_span,fit)),joint_nm=list(map(_span,joint)),holdout=predictions)
    return report,fit,joint,inner


def _strings(intervals):
    return [[str(a),str(b)] for a,b in intervals]


def compare(**marker):
    """Return fit-only marker intervals and held T shares before flat gain."""
    return _fit(**marker)[0]


def solve(*,marker,marker_minus_center_nm,independent_marker,spectrometer,alpha,**kwargs):
    """Add marker risk to the original count risk. Keep all fit-feasible intervals."""
    risk = _number(alpha)+_number(marker["risk"])
    if risk>=1:
        raise ValueError("reserve a separate marker risk")
    if independent_marker is not True:
        return dict(status="unresolved",reason="independent marker required")
    audit,fit,joint,inner = _fit(**marker)
    report = dict(marker=audit,combined_risk=_span([risk])[1],marker_minus_center_nm=marker_minus_center_nm)
    if not fit:
        return dict(report,status=audit["status"])
    prior = [_interval(spectrometer["source_interval_nm"])]
    a,b = _interval(marker_minus_center_nm)

    def transfer(intervals):
        return _intersect(prior,[(x-b,y-a) for x,y in intervals])

    branches = []
    possible = []
    consistent = transfer(inner)
    witness = None
    for interval in transfer(fit):
        spec = dict(spectrometer,source_interval_nm=_span(interval))
        result = _center(spectrometer=spec,alpha=alpha,**kwargs)
        branches.append(result)
        if result["status"]=="fit_mismatch":
            continue
        if "residual_W" not in result:
            return dict(report,status=result["status"],branches=branches)
        possible.append(result)
        for panel in result["panels"]:
            if panel.get("joint_weights"):
                center = _number(panel["trial_center_nm"])
                if witness is None and any(x<=center<=y for x,y in consistent):
                    segment = _intersect(inner,[(center+a,center+b)])[0]
                    line = sum(segment)/2
                    witness = dict(center_nm=str(center),marker_nm=str(line),
                                   marker_minus_center_nm=str(line-center),
                                   powers=panel["joint_weights"])
                    if "trial_drift" in panel:
                        witness["trial_drift"] = panel["trial_drift"]
                    if "joint_boxes" in audit:
                        for box in audit["joint_boxes"]:
                            lo,hi,u,v = map(Fraction,box)
                            if lo<=line<=hi:
                                witness["second_fraction"] = str((u+v)/2)
                                break
    if not possible:
        return dict(report,status="fit_mismatch",branches=branches)
    low = min(r["residual_W"][0] for r in possible)
    high = max(r["residual_W"][1] for r in possible)
    status = "above" if low>0 else "below" if high<0 else "unresolved"
    if witness is None:
        status = ("holdout_mismatch" if not transfer(joint) or all(r["status"]=="holdout_mismatch" for r in possible)
                  else "unresolved")
    predictions = []
    for rows in zip(*(r["holdout"] for r in possible)):
        key = "ratio" if "ratio" in rows[0] else "share"
        predictions.append({"id":rows[0]["id"],key:[min(r[key][0] for r in rows),max(r[key][1] for r in rows)]})
    return dict(report,status=status,branches=branches,residual_W=[low,high],holdout=predictions,
                matched=witness is not None,joint_witness=witness)


if __name__=="__main__":
    request = json.load(sys.stdin)
    run = solve if "marker" in request else compare
    print(json.dumps(run(**request),allow_nan=False))
