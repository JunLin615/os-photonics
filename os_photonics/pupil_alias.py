"""Exact-data scaling ambiguity for one common linear analyzer projection."""
from fractions import Fraction as F
import json
import sys

from .pupil_budget import _span
from .sector_pupil import _interval, _number


def enclose(*, masses, apparent_q, projection, response_W, fixed_W=0):
    """Bound an affine observable over all lab ±Q mixtures with the same data."""
    weights = list(map(_number,masses))
    observed = list(map(_number,apparent_q))
    lo,hi = _interval(projection)
    if (not weights or not len(weights)==len(observed)==len(response_W)
            or min(weights)<=0 or sum(weights)>1 or max(map(abs,observed))>1
            or lo< -1 or hi>1):
        raise ValueError("require positive power shares, bounded Q and a projection in [-1,1]")
    mean = _number(fixed_W)
    slopes = []
    for w,(plus,minus) in zip(weights,response_W):
        a,b = _number(plus)*w/2,_number(minus)*w/2
        mean += a+b
        slopes.append(a-b)
    floor = max(map(abs,observed))
    points = []
    arcs = []
    if not floor and lo<=0<=hi:
        # With no contrast each component's Q is independent.
        arcs.append([lo,hi])
        for sign in (-1,1):
            points.append((F(0),[F(sign if x>=0 else -sign) for x in slopes]))
    elif not floor:
        arcs.append([lo,hi])
        points.append((lo,observed))
    else:
        # At fixed nonzero projection k all Q_i = observed_i/k.
        # The observable is affine in 1/k on each connected component.
        for a,b in ((lo,min(hi,-floor)),(max(lo,floor),hi)):
            if a<=b:
                arcs.append([a,b])
                for k in (a,b):
                    points.append((k,[x/k for x in observed]))
    if not points:
        return dict(status="incompatible")
    trials = []
    for k,states in points:
        value = mean+sum(q*d for q,d in zip(states,slopes))
        trials.append((value,dict(projection=str(k),lab_q=list(map(str,states)),residual_W=str(value))))
    low,first = min(trials,key=lambda pair:pair[0])
    high,last = max(trials,key=lambda pair:pair[0])
    return dict(status="opposite" if low<0<high else "above" if low>0 else "below" if high<0 else "unresolved",
                feasible_projection=[_span(arc) for arc in arcs],residual_W=_span([low,high]),
                minimum=first,maximum=last)


if __name__=="__main__":
    print(json.dumps(enclose(**json.load(sys.stdin)),allow_nan=False))
