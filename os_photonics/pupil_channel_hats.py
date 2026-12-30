"""Transfer broad independent spectral standards to a signed contrast error."""
from fractions import Fraction as F
import json
import sys

from .pupil_budget import _span
from .pupil_moment_channel import _pooled, design
from .pupil_moment_counts import _value
from .pupil_moments import _moment
from .sector_pupil import _interval, _number


def solve(*,source,kind,risk,frames,gain,model,maximum,peak_error,knots,powers,
          matched_hats,known_states,independent_response,balanced_kernel,stationary,
          stable_dark,simultaneous,independent_poisson,unsaturated):
    """Each core frame measures a normalized piecewise affine hat spectrum."""
    if (kind not in ("synthetic","measured") or not isinstance(source,str) or not source.strip()
            or not 1e-12<=_number(risk)<1 or len(powers)!=2 or not 2<=len(knots)<=32
            or len(frames)!=2*len(knots)+1):
        raise ValueError("give provenance, risk, two spectra, all hat frames and one tail")
    plan = design(**model)
    result = dict(source=source,kind=kind,risk=risk,plan=plan,counts={})
    if not all(v is True for v in (matched_hats,known_states,independent_response,balanced_kernel,
                                    stationary,stable_dark,simultaneous,independent_poisson,unsaturated)):
        return dict(result,status="unresolved")
    cap = _number(maximum)
    peak = F(2) if peak_error is None else _number(peak_error)
    g,h = _interval(gain)
    knots = list(map(_value,knots))
    if (g<=0 or not 0<=cap<1 or not 0<=peak<=2 or knots[0]!=-1 or knots[-1]!=1
            or any(a>=b for a,b in zip(knots,knots[1:]))):
        raise ValueError("check gains, modulation, peak deviation and knots spanning [-1,1]")
    ref = list(map(_value,model["moments"]))
    n = len(ref)//2
    weights = {}
    design_means = {}
    for j in (0,1):
        p = list(map(_value,powers[j]))
        if (len(p)!=len(knots) or min(p)<0 or any(
                sum(v*_moment(knots,i,k) for i,v in enumerate(p))!=ref[n*j+k] for k in range(n))):
            raise ValueError("match the nominal reference moments and nonnegative hat masses")
        for i,v in enumerate(p):
            weights[j,i] = v
            design_means[j,i] = sum(F(c)*_moment(knots,i,k)
                                    for k,c in enumerate(plan["coefficients"][j]))
    core = ref[0]+ref[n]
    weights["tail",None] = 1-core
    # For the unknown departure of the actual source from the nominal,
    # integrate |modulation| times |actual contrast - design| against
    # the nominal core density. The fixed tail needs no such allowance.
    radius = cap*peak*core
    target = F(plan["nominal_contrast"])
    bounds = [-target-radius,-target+radius]
    seen = set()
    for row in frames:
        info = dict(row)
        j,i = info.pop("state"),info.pop("hat")
        if (not ((j=="tail" and i is None) or (type(j) is int and type(i) is int))
                or (j,i) not in weights):
            raise ValueError("supply each state and zero-based hat once, with one tail")
        w = weights.pop((j,i))
        key,dark = info["id"],info["dark"]["id"]
        if key in seen or dark in seen:
            raise ValueError("require unique reference frame IDs")
        seen.update((key,dark))
        _,limits = _pooled([info],risk/len(frames),g,h,maximum_count=2*10**12)
        if limits is None:
            return dict(result,status="count_mismatch")
        result["counts"][key] = _span(limits)
        if j!="tail":
            nominal = design_means[j,i]
            if limits[0]>nominal+peak or limits[1]<nominal-peak:
                return dict(result,status="peak_mismatch")
        for k,v in enumerate(_interval(result["counts"][key])):
            bounds[k] += w*v
    return dict(result,status="outer_only",contrast_error=_span(bounds),
                modulation_radius=_span([radius])[1])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
