"""Read an optical dual polynomial with one compensated two-port analyzer."""
from fractions import Fraction as F
from math import log
import json
import sys

from .count_limits import _mean_interval
from .pupil_budget import _span
from .pupil_gauge import _bernstein
from .pupil_moment_counts import _net_share, _share, _value
from .sector_pupil import _number, _interval


def design(*,source,nominal_W,residual_W,multipliers_W,moments):
    """Shift and scale both polynomials jointly, leaving the tail balanced."""
    _interval(nominal_W)
    y = list(map(_value,multipliers_W))
    ref = list(map(_value,moments))
    m = len(y)//2
    if (not isinstance(source,str) or not source.strip() or not 1<=m<=5 or len(y)!=2*m
            or len(ref)!=2*m or _number(residual_W)<0 or not 0<ref[0]+ref[m]<=1
            or any(abs(v)>ref[i//m*m] for i,v in enumerate(ref))):
        raise ValueError("give two moment rows with matched optical coefficients and source")
    # The optical offset cancels because total core power is fixed.
    polynomials = [y[:m],y[m:]]
    hull = [v for row in polynomials for v in _bernstein(row,64)]
    offset = (max(hull)+min(hull))/2
    scale = (max(hull)-min(hull))/2
    if not scale:
        raise ValueError("constant response needs no new measurement")
    for row in polynomials:
        row[0] -= offset
    target = sum(x*z for x,z in zip(sum(polynomials,[]),ref))/scale
    if abs(target)>ref[0]+ref[m]:
        raise ValueError("inconsistent reference moments")
    return dict(coefficients=[[str(v/scale) for v in row] for row in polynomials],
                offset_W=str(offset),scale_W=str(scale),nominal_contrast=str(target))


def solve(*,model,source,kind,frames,risk,gain,contrast_error,independent_response,balanced_kernel,
          stationary,stable_dark,simultaneous,independent_poisson,unsaturated):
    """Pool independent Poisson counts at one stationary analyzer setting."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(risk)<1 or not 1<=len(frames)<=32):
        raise ValueError("give provenance, family risk and 1–32 exposures")
    plan = design(**model)
    result = dict(model=model,plan=plan,source=source,kind=kind,risk=risk)
    if not all(x is True for x in (independent_response,balanced_kernel,stationary,stable_dark,
                                    simultaneous,independent_poisson,unsaturated)):
        return dict(result,status="unresolved")
    g,h = _interval(gain)
    # Error is actual minus designed contrast. Retain scalar radii.
    if isinstance(contrast_error,(list,tuple)):
        lower,upper = _interval(contrast_error)
    else:
        upper = _number(contrast_error)
        lower = -upper
    if g<=0 or lower>upper:
        raise ValueError("need positive gain bounds and a signed interval or nonnegative contrast radius")
    summary,net = _pooled(frames,risk,g,h)
    result.update(summary)
    if not net:
        return dict(result,status="count_mismatch")
    a,b = net
    moments = list(map(_value,model["moments"]))
    core = moments[0]+moments[len(moments)//2]
    l,r = max(-core,a-upper),min(core,b-lower)
    if l>r:
        return dict(result,status="contrast_mismatch")
    scale = F(plan["scale_W"])
    nominal = F(plan["nominal_contrast"])
    residual = _number(model["residual_W"])
    low,high = _interval(model["nominal_W"])
    bounds = [low-residual+scale*(l-nominal),high+residual+scale*(r-nominal)]
    return dict(result,status="outer_only",contrast=_span([l,r]),power_W=_span(bounds))


def _pooled(frames,risk,g,h,maximum_count=10**12):
    seen = set()
    ratio = _number(frames[0]["dark"]["duration_ratio"])
    if not 1e-9<=ratio<=1e9:
        raise ValueError("give the common blocked-to-bright duration ratio")
    for row in frames:
        dark = row["dark"]
        if (set(row)!={"id","T","C","dark"} or set(dark)!={"id","T","C","duration_ratio"}
                or _number(dark["duration_ratio"])!=ratio):
            raise ValueError("require paired frames with common relative duration")
        for record in (row,dark):
            key = record["id"]
            if (not isinstance(key,str) or not key.strip() or key in seen or
                    any(type(record[k]) is not int or not 0<=record[k]<=maximum_count for k in ("T","C"))):
                raise ValueError("use distinct IDs and valid raw counts")
            seen.add(key)
    pooled = {k:sum(r[k] for r in frames) for k in ("T","C")}
    blocked = {k:sum(r["dark"][k] for r in frames) for k in ("T","C")}
    # Half of family risk on the conditional share, one quarter on
    # bright total, and one eighth per blocked port.
    off = {k:tuple(F(v)/ratio for v in _mean_interval(n,log(16/risk))) for k,n in blocked.items()}
    p,q = _net_share(pooled,off,risk)
    result = dict(pooled=pooled,blocked=blocked)
    if p>1 or q<0:
        return result,None
    a,b = 2*_share(max(F(0),p),h)-1,2*_share(min(F(1),q),g)-1
    return result,(a,b)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
