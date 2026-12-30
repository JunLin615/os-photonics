"""Fixed simultaneous complementary counts for a piecewise-linear source."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_counts import _vertices
from .analyzer_state import _axis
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


def _photons(offsets, efficiency, anchor):
    # For a triangular basis on a half-segment the normalized moments
    # of t in [0,1] with density 2(1-t) are E[t]=1/3 and E[t²]=1/6.
    # Integrate wavelength times detection probability, up to hc.
    values = []
    for i,x in enumerate(offsets):
        mass = area = F(0)
        for j in (i-1,i+1):
            if 0 <= j < len(offsets):
                dx = offsets[j]-x
                a = anchor+x
                b = efficiency[i]
                dy = efficiency[j]-b
                mass += abs(dx)*(a*b+(a*dy+b*dx)/3+dx*dy/6)
                area += abs(dx)
        values.append(mass/area)
    return values


def _bounds(row, offsets, threshold, anchor, states):
    fields = {"id","T","C","split","gain_ratio"}
    analyzer = None
    if "analyzer_quv" in row:
        if states is None or anchor is None:
            raise ValueError("a polarized frame needs photon calibration and basis states")
        analyzer = _axis(row["analyzer_quv"])
        fields.add("analyzer_quv")
    fields.update({"response"} if anchor is None else {"efficiency_T","efficiency_C"})
    if (set(row) != fields or
            any(type(k) is not int or not 0 <= k <= 10**12 for k in (row["T"],row["C"]))):
        raise ValueError("provide raw integers and one calibrated complementary pair")
    g,h = _interval(row["gain_ratio"])
    if g <= 0:
        raise ValueError("expected positive gain")
    a,b = map(F,_conditional(row["T"],row["C"],threshold))
    lo,hi = a/(a+(1-a)*h),b/(b+(1-b)*g)
    if anchor is None:
        response = [_interval(r) for r in row["response"]]
        if len(response)!=len(offsets) or any(x<0 or y>1 for x,y in response):
            raise ValueError("expected one bounded response per knot")
        t0,t1 = (_coefficients(offsets, side) for side in zip(*response))
        c0,c1 = [1-x for x in t1],[1-x for x in t0]
    else:
        left,right = row["efficiency_T"],row["efficiency_C"]
        if len(left)!=len(offsets) or len(right)!=len(offsets):
            raise ValueError("expected two efficiencies per knot")
        curves = []
        for x,y in zip(left,right):
            l,r = _interval(x)
            s,t = _interval(y)
            if analyzer is not None:
                if min(l,s)<=0 or max(r,t)>1:
                    raise ValueError("expected positive conditional detection efficiencies")
                curves.append((l,r,s,t))
                continue
            if min(l,s)<0 or max(r,t)>1 or not 0<l+s<=1:
                raise ValueError("require passive efficiencies and a positive total floor")
            # Ratio extrema choose the lowest complementary endpoint.
            curves.append((l,min(r,1-s),s,min(t,1-l)))
        t0,t1,c0,c1 = (_photons(offsets,side,anchor) for side in zip(*curves))
        if analyzer is not None:
            shares = [(1+sum(x*y for x,y in zip(analyzer,state)))/2 for state in states]
            t0,t1 = ([x*f for x,f in zip(side,shares)] for side in (t0,t1))
            c0,c1 = ([x*(1-f) for x,f in zip(side,shares)] for side in (c0,c1))
    planes = [_plane([(1-hi)*x-hi*y for x,y in zip(t0,c1)],F(0)),
              _plane([lo*y-(1-lo)*x for x,y in zip(t1,c0)],F(0))]
    return (t0,c1),(t1,c0),planes,_span([lo,hi])


def _share(curves, point):
    t,c = (sum(a*b for a,b in zip(values,point)) for values in curves)
    return t/(t+c)


def compare(*, source, kind, offsets_nm, frames, alpha, simultaneous, independent_dark_free,
            unsaturated, fixed_shape, complete_support, photon_anchor_nm=None,
            basis_stokes=None):
    """Fit normalized source masses and predict held shares from raw pairs."""
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12 <= _number(alpha)<1):
        raise ValueError("declare provenance, kind and family risk")
    report = dict(source=source, kind=kind, alpha=alpha, offsets_nm=offsets_nm)
    if not all(flag is True for flag in (simultaneous,independent_dark_free,unsaturated,
                                         fixed_shape,complete_support)):
        return dict(report,status="unresolved",reason="count or spectral assumptions")
    offsets = list(map(_number,offsets_nm))
    anchor = None
    if photon_anchor_nm is not None:
        anchor = _number(photon_anchor_nm)
        if anchor<=0 or any(anchor+x<=0 for x in offsets):
            raise ValueError("positive calibration wavelengths required")
        report["photon_anchor_nm"] = photon_anchor_nm
    n = len(offsets)
    if not 2<=n<=4 or any(x>=y for x,y in zip(offsets,offsets[1:])):
        raise ValueError("the 3D vertex solver supports 2–4 ordered knots")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32 or
            {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fixed fit and held pairs")
    states = None
    if basis_stokes is not None:
        states = [_axis(row) for row in basis_stokes]
        if len(states)!=n:
            raise ValueError("one normalized Q,U,V per spectral knot")
        report["basis_stokes"] = basis_stokes
    threshold = math.log(2*len(frames)/alpha)
    fit,held = _domain(n),[]
    observed = {}
    for row in frames:
        key = row["id"]
        if not isinstance(key,str) or not key.strip() or key in observed:
            raise ValueError("require unique IDs")
        lo,hi,planes,observed[key] = _bounds(row,offsets,threshold,anchor,states)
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
        span = _span([_share(side,v) for v in vertices for side in (lo,hi)])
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
