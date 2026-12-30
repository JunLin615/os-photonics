"""Transport a fit-only analyzer region into laboratory pupil coordinates."""
import json
import math
import sys

from .analyzer_axis import compare
from .pupil_stokes import _clip, _vertices
from .sector_pupil import _interval, _number


def _sweep(q, u, a, b, arcs):
    # Dot (a,b) into Rot(2 theta)(q,u). Include every stationary point.
    x, y = a*q+b*u, b*q-a*u
    phase = math.atan2(y, x)
    radius = math.hypot(x,y)
    for lo, hi in arcs:
        left, right = math.radians(2*lo), math.radians(2*hi)
        for t in (left,right):
            yield x*math.cos(t)+y*math.sin(t)
        for i in range(-3,4):
            if left-1e-12 <= phase+i*math.pi <= right+1e-12:
                yield radius if i%2 == 0 else -radius


def transport(*, Q, U, projections, alignment, tangents=4):
    """Rotate an instrument-frame outer polygon using independent axis calibration."""
    audit = compare(**alignment)
    result = dict(alignment=audit, instrument=dict(Q=Q,U=U,projections=projections),
                  status=audit["status"], tangents=tangents)
    if "absolute_deg" not in audit:
        return result
    poly = _vertices(Q,U,1,tangents)
    directions = {(1,0):None, (0,1):None}
    for a,b,lo,hi in projections:
        x,y = _number(a),_number(b)
        low,high = _interval([lo,hi])
        if not x and not y:
            raise ValueError("zero analyzer projection")
        poly = _clip(_clip(poly,x,y,high),-x,-y,-low)
        directions[a,b] = None
    if not poly:
        return dict(result, status="incompatible")
    vertices = [(float(q),float(u)) for q,u in poly]
    strips = []
    for a,b in directions:
        values = [v for q,u in vertices for v in _sweep(q,u,a,b,audit["absolute_deg"])]
        pad = 1e-11*(abs(a)+abs(b))
        lo,hi = min(values)-pad, max(values)+pad
        if (a,b) in ((1,0),(0,1)):
            lo,hi = max(-1,lo), min(1,hi)
        strips.append([a,b,lo,hi])
    return dict(result, Q=strips[0][2:], U=strips[1][2:], projections=strips)


if __name__ == "__main__":
    print(json.dumps(transport(**json.load(sys.stdin)), allow_nan=False))
