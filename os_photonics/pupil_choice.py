"""Worst remaining wavelength diameter for a new two-port observation."""
from fractions import Fraction
import json
import sys

from .pupil_budget import _span
from .pupil_line import Mixture
from .pupil_marker import _segments
from .sector_pupil import _interval, _number


def _diameter(boxes,shares,width):
    # Each box admits new interval starts in [low-width,high].
    # A maximum diameter appears at one such left endpoint.
    starts = sorted((a-width,i) for i,(a,b) in enumerate(shares))
    best = (-1,None)
    active = set()
    for start,index in starts:
        active = {i for i in active if shares[i][1]>=start}
        active.add(index)
        left = min(boxes[i][0] for i in active)
        right = max(boxes[i][1] for i in active)
        if right-left>best[0]:
            best = right-left,max(start,0)
    return best


def rank(*,fit,candidates,width):
    """Rank calibrated edges by an outer bound, conditional on count precision."""
    limit = _number(width)
    if limit<0 or limit>1 or not candidates:
        raise ValueError("supply candidates and a T-share width in [0,1]")
    family = Mixture(**fit["mixture"],domain=_interval(fit["marker_nm"]))
    boxes = [tuple(map(Fraction,row)) for row in fit["fit_boxes"]]
    if not boxes or any(not (0<lo<=hi and family.fraction[0]<=a<=b<=family.fraction[1])
                        for lo,hi,a,b in boxes):
        raise ValueError("need nonempty ordered fitted power and wavelength boxes")
    low,high = _interval(fit["marker_nm"])
    if any(lo<low or hi>high for lo,hi,_,_ in boxes):
        raise ValueError("wavelength box falls outside the marker prior")
    scores = []
    seen = set()
    for row in candidates:
        key = row["id"]
        table = row["table"]
        g,h = _interval(row["gain_ratio"])
        if not isinstance(key,str) or not key.strip() or key in seen or g<=0:
            raise ValueError("supply unique IDs and positive gains")
        seen.add(key)
        _segments(table,family.support)
        shares = []
        for box in boxes:
            a,b = _interval(family.prediction(table,[box]))
            shares.append((g*a/(g*a+1-a),h*b/(h*b+1-b)))
        bound,start = _diameter(boxes,shares,limit)
        scores.append((bound,dict(id=key,diameter_nm=_span([bound])[1],
                                   interval=_span([start,min(1,start+limit)]),
                                   shares=[_span(s) for s in shares])))
    return dict(selected=min(scores,key=lambda s:s[0])[1]["id"],scores=[s for _,s in scores],
                width=width)


if __name__=="__main__":
    print(json.dumps(rank(**json.load(sys.stdin)),allow_nan=False))
