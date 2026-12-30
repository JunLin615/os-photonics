"""Fixed simultaneous complementary counts for a piecewise-linear source."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_counts import _vertices
from .count_limits import _conditional
from .pupil_budget import _span
from .sector_pupil import _interval, _number


def _coefficients(offsets, response):
    # Integrate each normalized linear basis function times the linear
    # instrument response exactly on its adjacent spectral segments.
    values = []
    for i,x in enumerate(offsets):
        mass = area = F(0)
        for j in (i-1,i+1):
            if 0 <= j < len(offsets):
                length = abs(offsets[j]-x)
                mass += length*(2*response[i]+response[j])/3
                area += length
        values.append(mass/area)
    return values


def _plane(values, upper):
    # Eliminate the final normalized basis weight. Fix unused coordinates
    # to zero so the same 3D rational vertex enumeration covers 2–4 knots.
    axis = [x-values[-1] for x in values[:-1]]
    return (*axis,*([F(0)]*(3-len(axis))),upper-values[-1])


def _domain(n):
    cuts = []
    for i in range(3):
        axis = tuple(F(i==j) for j in range(3))
        cuts.append((*(-x for x in axis),F(0)))
        if i >= n-1:
            cuts.append((*axis,F(0)))
    cuts.append((F(1),F(1),F(1),F(1)))
    return cuts


def _masses(cuts, n):
    return [(*v[:n-1],1-sum(v)) for v in _vertices(cuts)]


def _bounds(row, offsets, threshold):
    if (set(row) != {"id","T","C","split","response","gain_ratio"} or
            any(type(k) is not int or not 0 <= k <= 10**12 for k in (row["T"],row["C"]))):
        raise ValueError("provide raw integers and one calibrated complementary pair")
    response = [_interval(r) for r in row["response"]]
    g,h = _interval(row["gain_ratio"])
    if len(response)!=len(offsets) or any(x<0 or y>1 for x,y in response) or g<=0:
        raise ValueError("expected a positive gain and one bounded response per knot")
    a,b = map(F,_conditional(row["T"],row["C"],threshold))
    lo,hi = a/(a+(1-a)*h),b/(b+(1-b)*g)
    lower,upper = (_coefficients(offsets, side) for side in zip(*response))
    planes = [_plane(lower,hi), _plane([-x for x in upper],-lo)]
    return lower,upper,planes,_span([lo,hi])


def _dot(values, point):
    return sum(a*b for a,b in zip(values,point))


def compare(*, source, kind, offsets_nm, frames, alpha, simultaneous, independent_dark_free,
            unsaturated, fixed_shape, complete_support):
    """Fit normalized source masses and predict held shares from raw pairs."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12 <= _number(alpha)<1):
        raise ValueError("declare provenance, kind and family risk")
    report = dict(source=source, kind=kind, alpha=alpha, offsets_nm=offsets_nm)
    if not all(flag is True for flag in (simultaneous,independent_dark_free,unsaturated,
                                         fixed_shape,complete_support)):
        return dict(report,status="unresolved",reason="count or spectral assumptions")
    offsets = list(map(_number,offsets_nm))
    n = len(offsets)
    if not 2<=n<=4 or any(x>=y for x,y in zip(offsets,offsets[1:])):
        raise ValueError("the 3D vertex solver supports 2–4 ordered knots")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32 or
            {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fixed fit and held pairs")
    threshold = math.log(2*len(frames)/alpha)
    fit,held = _domain(n),[]
    observed = {}
    for row in frames:
        key = row["id"]
        if not isinstance(key,str) or not key.strip() or key in observed:
            raise ValueError("require unique IDs")
        lo,hi,planes,observed[key] = _bounds(row,offsets,threshold)
        if row["split"] == "fit":
            fit.extend(planes)
        else:
            held.append((key,lo,hi,planes))
    report["observed"] = observed
    vertices = _masses(fit,n)
    if not vertices:
        return dict(report,status="fit_mismatch")
    joint = fit.copy()
    predictions = []
    for key,lo,hi,planes in held:
        span = _span([_dot(side,v) for v in vertices for side in (lo,hi)])
        predictions.append(dict(id=key,share=span,not_excluded=bool(_masses(fit+planes,n))))
        joint.extend(planes)
    accepted = _masses(joint,n)
    # Homogeneous integer weights survive JSON exactly as decimal strings.
    rays = []
    for point in vertices:
        common = math.lcm(*(x.denominator for x in point))
        rays.append([str(int(x*common)) for x in point])
    profile = dict(source=source,kind=kind,knots=[[x,0,1] for x in offsets_nm],
                   missing_fraction=0,mass_rays=rays)
    return dict(report,status="not_excluded" if accepted else "holdout_mismatch",
                holdout=predictions, profile=profile,
                joint_masses=list(map(float,accepted[0])) if accepted else None)


if __name__ == "__main__":
    print(json.dumps(compare(**json.load(sys.stdin)),allow_nan=False))
