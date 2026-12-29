"""Outer feasibility sets for a fixed shift and flat throughput. Standard library."""
from bisect import bisect_right
import json
import math
import sys


def clip(polygon, signed):
    """Keep signed >= 0 on a convex polygon, retaining boundary points."""
    out = []
    for i,p in enumerate(polygon):
        q = polygon[i-1]
        a,b = signed(q),signed(p)
        if (a<0)!=(b<0):
            t = a/(a-b)
            out.append(tuple((1-t)*x+t*y for x,y in zip(q,p)))
        if b>=0:
            out.append(p)
    return out


def surfaces(polygon, lower, upper):
    """Vertices on the lower and upper envelopes of affine background limits."""
    for side,planes in ((-1,lower),(1,upper)):
        for plane in planes:
            region = polygon
            for other in planes:
                if other is not plane:
                    region = clip(region,lambda p:side*(other(p)-plane(p)))
                if not region:
                    break
            for t,z in region:
                yield t,z,plane((t,z))


def identify(table, request):
    """Use signal-only, dark-corrected optical powers, common gain q>0."""
    grid,curve = table["signal_shift_nm"],table["signal_W"]
    error = table["signal_error_W"]
    left,right = request["shift_nm"]
    low,high = request["throughput"]
    back_lo,back_hi = request.get("background_W",[0,0])
    readings = request["readings"]
    probe = request["predict_offset_nm"]
    for item in (request,table):
        if not isinstance(item["source"],str) or not item["source"].strip():
            raise ValueError("Missing provenance")
    numbers = [back_lo,back_hi,*grid,*curve,error,left,right,low,high,probe]
    for row in readings:
        numbers.extend([row["offset_nm"],row["power_W"],row["error_W"]])
    if (not all(type(v) in (float,int) and math.isfinite(v) for v in numbers)
            or back_hi<back_lo or not 0<low<=high<=1 or not left<=right or not math.isfinite(1/low)
            or len(grid)!=len(curve) or len(grid)<2 or not readings or error<0
            or not all(a<b for a,b in zip(grid,grid[1:]))
            or any(r["error_W"]<0 for r in readings)):
        raise ValueError("Invalid signal table, prior or readings")
    if request.get("fixed_linear_response") is not True:
        return dict(status="unresolved",reason="response")
    offsets = [row["offset_nm"] for row in readings]+[probe]
    if left+min(offsets)<grid[0] or right+max(offsets)>grid[-1]:
        return dict(status="unresolved",reason="coverage")

    def value(x):
        i = max(0,min(len(grid)-2,bisect_right(grid,x)-1))
        t = (x-grid[i])/(grid[i+1]-grid[i])
        return curve[i]*(1-t)+curve[i+1]*t

    cuts = sorted({left,right}|{x-d for d in offsets for x in grid if left<x-d<right})
    pieces = []
    if len(cuts)==1:
        cuts.append(right)
    for a,b in zip(cuts,cuts[1:]):
        # Coordinates are local interval parameter and reciprocal throughput.
        polygon = [(0.,1/high),(1.,1/high),(1.,1/low),(0.,1/low)]
        lower = [lambda p:back_lo*p[1]]
        upper = [lambda p:back_hi*p[1]]
        for row in readings:
            d,m,e = row["offset_nm"],row["power_W"],row["error_W"]
            f,g = value(a+d),value(b+d)
            lower.append(lambda p,r=m-e,c=f,s=g-f:r*p[1]-c-s*p[0]-error)
            upper.append(lambda p,r=m+e,c=f,s=g-f:r*p[1]-c-s*p[0]+error)
        # The same post-gain background must satisfy every reading.
        for lo in lower:
            for hi in upper:
                polygon = clip(polygon,lambda p:hi(p)-lo(p))
            if not polygon:
                break
        if polygon:
            vertices = [[a+(b-a)*t,z] for t,z in polygon]
            hull = [[a+(b-a)*t,z,h] for t,z,h in surfaces(polygon,lower,upper)]
            if not hull:
                raise ValueError("Unresolved background intersection")
            pred = [(value(x+probe)+h+side*error)/z for x,z,h in hull for side in (-1,1)]
            pieces.append(dict(shift_nm_inverse_q=vertices,prediction_W=[min(pred),max(pred)],
                               shift_nm_inverse_q_scaled_background_W=hull))
    if not pieces:
        return dict(status="inconsistent")
    def bounds(v):
        return [min(v),max(v)]
    points = [point for p in pieces for point in p["shift_nm_inverse_q"]]
    return dict(status="outer_only",pieces=pieces,source=request["source"],model_source=table["source"],
                shift_nm=bounds([x for x,z in points]),throughput=bounds([1/z for x,z in points]),
                background_W=bounds([h/z for p in pieces for _,z,h in p["shift_nm_inverse_q_scaled_background_W"]]),
                prediction_W=bounds([v for p in pieces for v in p["prediction_W"]]))


if __name__ == "__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    print(json.dumps(identify(table,json.load(sys.stdin)),allow_nan=False))
