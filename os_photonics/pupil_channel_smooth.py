"""Independent line counts with a curvature budget for contrast error."""
from bisect import bisect_right
from fractions import Fraction as F
import json
import sys

from .pupil_budget import _span, _rounded
from .pupil_channel_lines import _value_at
from .pupil_moment_channel import _pooled, design
from .pupil_moment_counts import _value
from .pupil_moments import _moment
from .sector_pupil import _interval, _number


def _weights(xs,knots,powers):
    # Product of piecewise affine nominal density and calibration hats.
    density = [2*p/(knots[min(i+1,len(knots)-1)]-knots[max(i-1,0)])
               for i,p in enumerate(powers)]
    weights = [F(0)]*len(xs)
    grid = sorted(set(xs).union(knots))
    for a,b in zip(grid,grid[1:]):
        i = bisect_right(knots,a)-1
        j = bisect_right(xs,a)-1
        for t,u in ((a,1),((a+b)/2,4),(b,1)):
            f = (t-knots[i])/(knots[i+1]-knots[i])
            m = (b-a)*u*((1-f)*density[i]+f*density[i+1])/6
            d = (t-xs[j])/(xs[j+1]-xs[j])
            weights[j] += m*(1-d)
            weights[j+1] += m*d
    return weights


def _band(a,b,x,left,right,M):
    t = (x-a)/(b-a)
    e = M*(x-a)*(b-x)/2
    return [(1-t)*left[i]+t*right[i]+s*e for i,s in enumerate((-1,1))]


def _peak(xs,rows,M):
    # Maximize the upper chord of each signed deviation plus the
    # interpolation remainder. Clip the vertex to the current interval.
    best = F(0)
    for a,b in zip(xs,xs[1:]):
        r = M*(b-a)**2/2
        for i,sign in enumerate((-1,1)):
            u,v = sign*rows[a][i],sign*rows[b][i]
            t = min(1,max(0,(v-u+r)/(2*r))) if r else int(v>u)
            best = max(best,u+(v-u)*t+r*t*(1-t))
    return min(F(2),best)


def _windows(bands,fit,plan,seen,risk,g,h,M):
    checks = []
    floor = F(0)
    for row in bands:
        info = dict(row)
        j = info.pop("state")
        a,b = _interval(info.pop("window"))
        tilt = _number(info.pop("tilt",0))
        if abs(tilt)>1:
            raise ValueError("window tilt must stay in [-1,1]")
        if type(j) is not int or j not in (0,1) or a>=b or a not in fit[j] or b not in fit[j]:
            raise ValueError("match window endpoints to distinct ordered fit lines in that state")
        for key in (info["id"],info["dark"]["id"]):
            if key in seen:
                raise ValueError("require unique line and window frame IDs")
            seen.add(key)
        _,pair = _pooled([info],risk,g,h,maximum_count=2*10**12)
        if pair is None:
            return dict(status="count_mismatch",window=info["id"])
        # Normalized density (1 + tilt*(2*t-1)) dt, t=(x-a)/(b-a).
        slope = 2*tilt/(b-a)
        offset = 1-tilt-slope*a
        nominal = sum(F(c)*(offset*(b**k-a**k)/k+slope*(b**(k+1)-a**(k+1))/(k+1))
                      for k,c in enumerate(plan["coefficients"][j],1))/(b-a)
        l,r = (v-nominal for v in pair)
        t_mean = F(1,2)+tilt/6
        u,v = (x+(y-x)*t_mean for x,y in zip(fit[j][a],fit[j][b]))
        # The odd tilt integrates to zero against the even remainder.
        # Integrate the pointwise chord remainder M(x-a)(b-x)/2.
        factor = (b-a)**2/12
        bound = max(F(0),l-v,u-r)/factor
        floor = max(floor,bound)
        checks.append(dict(id=info["id"],observed=_span([l,r]),
                           prediction=_span([u-M*factor,v+M*factor]),
                           curvature_min=_rounded(bound,False),conflict=bound>M))
    return dict(bands=checks,curvature_min=_rounded(floor,False),
                status="window_mismatch" if floor>M else "outer_only")


def solve(*,source,kind,risk,frames,gain,model,maximum,curvature,knots,powers,
          known_states,independent_response,balanced_kernel,stationary,stable_dark,
          simultaneous,independent_poisson,unsaturated,bands=(),uniform_windows=False,affine_windows=False):
    """Calibrate actual minus designed contrast, with one held line per state."""
    if (kind not in ("synthetic","measured") or not isinstance(source,str) or not source.strip()
            or not 1e-12<=_number(risk)<1 or not 7<=len(frames)<=1027 or len(powers)!=2):
        raise ValueError("give provenance, risk, 7–1027 reference pairs and two spectra")
    plan = design(**model)
    result = dict(source=source,kind=kind,risk=risk,plan=plan,counts={},holdout=[])
    if not isinstance(bands,(list,tuple)) or len(bands)>1024:
        raise ValueError("give at most 1024 independent window frames")
    if bands and affine_windows is not True and (
            uniform_windows is not True or any("tilt" in row for row in bands)):
        return dict(result,status="unresolved")
    frame_risk = risk/(len(frames)+len(bands))
    if curvature is None or not all(v is True for v in (
            known_states,independent_response,balanced_kernel,stationary,stable_dark,
            simultaneous,independent_poisson,unsaturated)):
        return dict(result,status="unresolved")
    cap,M = _number(maximum),_number(curvature)
    g,h = _interval(gain)
    knots = list(map(_value,knots))
    if (g<=0 or not 0<=cap<1 or M<0 or not 2<=len(knots)<=32 or
            knots[0]!=-1 or knots[-1]!=1 or any(a>=b for a,b in zip(knots,knots[1:]))):
        raise ValueError("check gain, modulation, curvature and ordered knots spanning [-1,1]")
    seen = set()
    fit = [{},{}]
    held = {}
    tail = None
    for row in frames:
        info = dict(row)
        state,x,split = info.pop("state"),info.pop("x"),info.pop("split")
        key,dark = info["id"],info["dark"]["id"]
        if key in seen or dark in seen:
            raise ValueError("require unique calibration frame IDs")
        seen.update((key,dark))
        _,limits = _pooled([info],frame_risk,g,h,maximum_count=2*10**12)
        if limits is None:
            return dict(result,status="count_mismatch")
        result["counts"][key] = _span(limits)
        if state=="tail" and x is None and split=="fit" and tail is None:
            tail = limits
            continue
        if type(state) is not int or state not in (0,1) or abs(_number(x))>1:
            raise ValueError("use states 0,1 or one tail fit with x=null")
        x = _number(x)
        q = _value_at(list(map(F,plan["coefficients"][state])),x)
        error = [v-q for v in _interval(result["counts"][key])]
        if split=="fit" and x not in fit[state]:
            fit[state][x] = error
        elif split=="holdout" and state not in held:
            held[state] = x,error,key
        else:
            raise ValueError("use distinct lines and one holdout per state")
    if tail is None or len(held)!=2:
        raise ValueError("need a tail and two held lines")
    ref = list(map(_value,model["moments"]))
    n = len(ref)//2
    bounds = [t*(1-ref[0]-ref[n]) for t in tail]
    peaks = []
    status = "outer_only"
    for j,rows in enumerate(fit):
        xs = sorted(rows)
        x,observed,key = held[j]
        p = list(map(_value,powers[j]))
        if (len(xs)<2 or xs[0]!=-1 or xs[-1]!=1 or x in rows or len(p)!=len(knots)
                or min(p)<0 or any(sum(v*_moment(knots,i,k) for i,v in enumerate(p))
                                  !=ref[n*j+k] for k in range(n))):
            raise ValueError("span [-1,1], reserve a line and match nominal hat moments")
        for a,b,c in zip(xs,xs[1:],xs[2:]):
            lo,hi = _band(a,c,b,rows[a],rows[c],M)
            if hi<rows[b][0] or lo>rows[b][1]:
                status = "curvature_mismatch"
        i = bisect_right(xs,x)
        a,b = xs[i-1:i+1]
        lo,hi = _band(a,b,x,rows[a],rows[b],M)
        result["holdout"].append(dict(id=key,error=_span([lo,hi])))
        if (hi<observed[0] or lo>observed[1]) and status=="outer_only":
            status = "holdout_mismatch"
        peaks.append(_peak(xs,rows,M))
        weights = _weights(xs,knots,p)
        remainder = M*max((b-a)**2 for a,b in zip(xs,xs[1:]))/8
        # Integrate a signed chord. For unknown modulation bound the
        # absolute chord by interpolating the absolute endpoint bounds.
        radius = cap*sum(w*max(map(abs,rows[t])) for w,t in zip(weights,xs))
        radius += (1+cap)*remainder*sum(p)
        for i,s in enumerate((-1,1)):
            bounds[i] += sum(w*rows[t][i] for w,t in zip(weights,xs))+s*radius
    if bands:
        checks = _windows(bands,fit,plan,seen,frame_risk,g,h,M)
        check_status = checks.pop("status")
        result.update(checks)
        if status=="outer_only":
            status = check_status
    result["status"] = status
    if status=="outer_only":
        result["contrast_error"] = _span(bounds)
        result["peak_error"] = _span(peaks)[1]
    return result


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
