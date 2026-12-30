"""Independent line calibration for a cubic balanced channel and one tail."""
from fractions import Fraction as F
from itertools import product
import json
import sys

from .pupil_budget import _span
from .pupil_gauge import _bernstein
from .pupil_moment_channel import _pooled, design
from .pupil_moment_counts import _value
from .sector_pupil import _interval, _number


def _value_at(coeff,x):
    return sum(c*x**i for i,c in enumerate(coeff))


def _interpolate(xs,values):
    coeff = [F(0)]*4
    for x,v in zip(xs,values):
        poly = [v]
        for other in xs:
            if other!=x:
                poly = [(a-other*b)/(x-other) for a,b in zip([0]+poly,poly+[0])]
        coeff = [a+b for a,b in zip(coeff,poly)]
    return coeff


def solve(*,source,kind,risk,frames,gain,model,maximum,cubic,known_states,
          independent_response,balanced_kernel,stationary,stable_dark,
          simultaneous,independent_poisson,unsaturated):
    if (kind not in ("synthetic","measured") or not isinstance(source,str) or not source.strip()
            or not 1e-12<=_number(risk)<1 or len(frames)!=11 or len(model["moments"])!=8):
        raise ValueError("give provenance, risk, 11 reference pairs and a cubic model")
    plan = design(**model)
    report = dict(source=source,kind=kind,risk=risk,plan=plan,counts={})
    if not all(v is True for v in (cubic,known_states,independent_response,balanced_kernel,
                                    stationary,stable_dark,simultaneous,independent_poisson,unsaturated)):
        return dict(report,status="unresolved")
    cap = _number(maximum)
    g,h = _interval(gain)
    if g<=0 or not 0<=cap<1:
        raise ValueError("require positive gains and the model modulation cap in [0,1)")
    seen = set()
    states = [[],[]]
    held = {}
    tail = None
    for row in frames:
        info = dict(row)
        state,x,split = info.pop("state"),info.pop("x"),info.pop("split")
        key,dark = info["id"],info["dark"]["id"]
        if key in seen or dark in seen:
            raise ValueError("require unique calibration frame IDs")
        seen.update((key,dark))
        _,limits = _pooled([info],risk/len(frames),g,h,maximum_count=2*10**12)
        if limits is None:
            return dict(report,status="count_mismatch")
        report["counts"][key] = _span(limits)
        if state=="tail" and x is None and split=="fit" and tail is None:
            tail = limits
        elif type(state) is int and state in (0,1) and abs(_number(x))<=1:
            if split=="fit":
                states[state].append((_number(x),limits))
            elif split=="holdout" and state not in held:
                held[state] = (_number(x),limits,key)
            else:
                raise ValueError("need one holdout per state")
        else:
            raise ValueError("use states 0,1 or a single tail fit with x=null")
    if tail is None or len(held)!=2 or any(len(rows)!=4 for rows in states):
        raise ValueError("require four fit lines and one holdout per state and one tail")
    moments = list(map(_value,model["moments"]))
    total = moments[0]+moments[4]
    report["holdout"] = []
    largest = max(map(abs,tail))
    weighted = largest*(1-total)
    possible = True
    for j,rows in enumerate(states):
        x,(lo,hi),key = held[j]
        xs,limits = zip(*rows)
        if len(set(xs))!=4 or x in xs:
            raise ValueError("give distinct calibration wavelengths within each state")
        predicted = []
        nominal = list(map(F,plan["coefficients"][j]))
        reference = moments[4*j:4*j+4]
        local = F(0)
        # Linear interpolation operator on the four fitted values.
        # Absolute error and the Bernstein support are convex, so
        # checking every corner suffices for a safe upper bound.
        for corner in product(*limits):
            curve = _interpolate(xs,corner)
            predicted.append(_value_at(curve,x))
            delta = [a-b for a,b in zip(curve,nominal)]
            peak = max(map(abs,_bernstein(delta,32)))
            largest = max(largest,peak)
            mean = abs(sum(a*b for a,b in zip(delta,reference)))
            local = max(local,mean+cap*peak*reference[0])
        weighted += local
        report["holdout"].append(dict(id=key,contrast=_span(predicted)))
        possible &= min(predicted)<=hi and max(predicted)>=lo
    return dict(report,status="outer_only" if possible else "holdout_mismatch",
                uniform=_span([largest])[1],weighted=_span([min(largest,weighted)])[1])


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
