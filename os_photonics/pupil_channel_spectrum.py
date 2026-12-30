"""Infer one shared tilt from independent normalized hat spectra."""
import json
import sys

from .pupil_budget import _span
from .pupil_moment_channel import _pooled
from .pupil_moment_counts import _value
from .pupil_moments import _moment
from .sector_pupil import _interval, _number


def _clip(lo,hi,a,b):
    # Keep a+b*s >= 0. Normalization is positive on the prior.
    if b>0:
        lo = max(lo,-a/b)
    elif b<0:
        hi = min(hi,-a/b)
    elif a<0:
        return None
    return (lo,hi) if lo<=hi else None


def solve(*,source,kind,knots,prior,risk,gain,frames,matched_hats,verified_split,
          stationary,stable_dark,simultaneous,independent_poisson,unsaturated):
    """Fit E[x] and test E[x²] without passing validation data into the fit."""
    xs = list(map(_value,knots))
    lo,hi = _interval(prior)
    g,h = _interval(gain)
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(risk)<1 or not -1<lo<=hi<1 or g<=0
            or not 2<=len(xs)<=32 or xs[0]!=-1 or xs[-1]!=1
            or any(a>=b for a,b in zip(xs,xs[1:])) or len(frames)!=4*len(xs)):
        raise ValueError("check source, gain, slope prior, risk, knots and frame count")
    result = dict(source=source,kind=kind,risk=risk,knots=knots,counts={})
    if not all(v is True for v in (matched_hats,verified_split,stationary,stable_dark,
                                  simultaneous,independent_poisson,unsaturated)):
        return dict(result,status="unresolved")
    missing = {(j,i,k) for j in (0,1) for i in range(len(xs)) for k in (1,2)}
    seen = set()
    bounds = [(lo,hi)]*2
    for raw in frames:
        row = dict(raw)
        key = tuple(row.pop(t) for t in ("state","hat","moment"))
        if any(type(t) is not int for t in key) or key not in missing:
            raise ValueError("need each state, hat and moment once")
        missing.remove(key)
        _,i,k = key
        for label in (row["id"],row["dark"]["id"]):
            if label in seen or not isinstance(label,str) or label.strip()!=label:
                raise ValueError("use distinct frame IDs")
            seen.add(label)
        _,pair = _pooled([row],risk/len(frames),g,h,maximum_count=2*10**12)
        if pair is None:
            return dict(result,status="count_mismatch")
        result["counts"][row["id"]] = _span(pair)
        # l <= (m_k+s*m_{k+1})/(1+s*m_1) <= r
        l,r = pair
        u,v,w = (_moment(xs,i,t) for t in (1,k,k+1))
        for a,b in ((v-l,w-l*u),(r-v,r*u-w)):
            if bounds[k-1] is not None:
                bounds[k-1] = _clip(*bounds[k-1],a,b)
    fit,held = bounds
    if fit is None:
        return dict(result,status="slope_mismatch")
    result["fit"] = _span(fit)
    if held is None or max(fit[0],held[0])>min(fit[1],held[1]):
        return dict(result,status="holdout_mismatch")
    return dict(result,status="outer_only",slope=result["fit"])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
