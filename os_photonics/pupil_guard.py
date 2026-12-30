"""Constrain power missed by a spectrometer with separate, calibrated guard pairs."""
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_color import solve as _color
from .pupil_spectrometer import _cuts, _domain, _masses
from .sector_pupil import _interval, _number


def _response(values, n, reference):
    if len(values)!=n:
        raise ValueError("one response interval per band required")
    pairs = [_interval(pair) for pair in values]
    if any(lo<0 or reference and not lo for lo,_ in pairs):
        raise ValueError("require nonnegative responses and strictly positive reference floors")
    return tuple(zip(*pairs))


def _ratio(curves, weights):
    t,c = (sum(a*b for a,b in zip(row,weights)) for row in curves)
    return t/c


def compare(*, source, kind, bands, frames, alpha, simultaneous, independent_poisson,
            unsaturated, fixed_distribution):
    """Return fit-only power bounds and held guard-to-reference ratios."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(alpha)<1):
        raise ValueError("declare provenance, kind and family risk")
    report = dict(source=source,kind=kind,bands=bands,alpha=alpha)
    if not all(x is True for x in (simultaneous,independent_poisson,unsaturated,fixed_distribution)):
        return dict(report,status="unresolved",reason="guard count or illumination assumptions")
    n = len(bands)
    if (not isinstance(bands,list) or not 2<=n<=4 or bands[0]!="core"
            or any(not isinstance(b,str) or not b.strip() for b in bands) or len(set(bands))!=n):
        raise ValueError("provide core followed by 1–3 distinct outside bands")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32
            or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fit and held pairs")
    seen = set()
    fit,held = _domain(n),[]
    raw = {}
    for row in frames:
        if set(row)!={"id","T","C","dark","split","signal","reference"}:
            raise ValueError("expected paired counts, blocked frame and response intervals")
        key = row["id"]
        dark = _Dark(row["dark"],1,alpha/len(frames))
        if not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen:
            raise ValueError("do not reuse frame IDs")
        seen.update((key,dark.key))
        net = dark.add(row)
        raw[key] = dark.describe()
        t0,t1 = _response(row["signal"],n,False)
        c0,c1 = _response(row["reference"],n,True)
        low,high = (t0,c1),(t1,c0)
        # Intersect using the bounded probability T/(T+C) even if
        # the reference mean can vanish. Report T/C for the held rows.
        limits = dark.probability(net) if net else None
        cuts,_ = _cuts(low,high,F(1),F(1),limits)
        if row["split"]=="fit":
            fit.extend(cuts)
        else:
            held.append((key,low,high,cuts))
    report["counts"] = raw
    points = _masses(fit,n)
    if not points:
        return dict(report,status="fit_mismatch")
    joint = fit.copy()
    predictions = []
    for key,a,b,cuts in held:
        values = [_ratio(side,p) for p in points for side in (a,b)]
        predictions.append(dict(id=key,ratio=_span(values),not_excluded=bool(_masses(fit+cuts,n))))
        joint.extend(cuts)
    witnesses = _masses(joint,n)
    return dict(report,status="not_excluded" if witnesses else "holdout_mismatch",
                joint_weights=list(map(float,witnesses[0])) if witnesses else None,
                outside_fraction=_span([1-p[0] for p in points]),
                band_fractions=[_span([p[i] for p in points]) for i in range(n)],
                holdout=predictions)


def solve(*, guard, spectrometer, alpha, guard_risk, blind_outside, same_distribution, **kwargs):
    """Apply the guard upper bound to a spectrometer blind outside the core."""
    if blind_outside is not True or same_distribution is not True:
        return dict(status="unresolved",reason="guard and spectrometer support")
    if ("outside" in spectrometer or spectrometer["complete_support"] is not False
            or "alpha" in guard or not 1e-12<=_number(guard_risk)<_number(alpha)<1):
        raise ValueError("declare incomplete support and allocate guard risk within total risk")
    remainder = _number(alpha)-_number(guard_risk)
    if remainder < _number(2e-12):
        raise ValueError("reserve risk for spectrometer and pilot")
    result = compare(**guard,alpha=guard_risk)
    report = dict(guard=result,alpha=alpha)
    if "outside_fraction" not in result:
        return dict(report,status=result["status"])
    upper = result["outside_fraction"][1]
    if upper>=1:
        status = "unresolved" if result["status"]=="not_excluded" else result["status"]
        return dict(report,status=status,reason="no positive core power floor")
    outside = dict(max_fraction=upper,max_lambda_efficiency_nm=0)
    # Blind pairs have arbitrary brightness. Any nonzero core fraction
    # rescales brightness without changing their mean ratios.
    pupil = _color(**kwargs,alpha=_span([remainder])[0],
                   spectrometer=dict(spectrometer,outside=outside))
    status = pupil["status"] if result["status"]=="not_excluded" else result["status"]
    audit = pupil.get("spectrum",{})
    if result["joint_weights"] and audit.get("joint_masses"):
        core,*other = result["joint_weights"]
        report["joint_power_fractions"] = dict(
            core_components=[core*x for x in audit["joint_masses"]],outside_bands=other)
    return dict(report,status=status,pupil=pupil)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
