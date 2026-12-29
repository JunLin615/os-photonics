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


def identify(table, request):
    """Use signal-only, dark-corrected optical powers, common gain q>0."""
    grid,curve = table["signal_shift_nm"],table["signal_W"]
    error = table["signal_error_W"]
    left,right = request["shift_nm"]
    low,high = request["throughput"]
    readings = request["readings"]
    probe = request["predict_offset_nm"]
    for item in (request,table):
        if not isinstance(item["source"],str) or not item["source"].strip():
            raise ValueError("Missing provenance")
    numbers = [*grid,*curve,error,left,right,low,high,probe]
    for row in readings:
        numbers.extend([row["offset_nm"],row["power_W"],row["error_W"]])
    if (not all(type(v) in (float,int) and math.isfinite(v) for v in numbers)
            or not 0<low<=high<=1 or not left<=right or not math.isfinite(1/low)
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
        for row in readings:
            d,m,e = row["offset_nm"],row["power_W"],row["error_W"]
            f,g = value(a+d),value(b+d)
            polygon = clip(polygon,lambda p:f+(g-f)*p[0]+error-(m-e)*p[1])
            polygon = clip(polygon,lambda p:(m+e)*p[1]-f-(g-f)*p[0]+error)
            if not polygon:
                break
        if polygon:
            vertices = [[a+(b-a)*t,z] for t,z in polygon]
            pred = [(value(x+probe)+side*error)/z for x,z in vertices for side in (-1,1)]
            pieces.append(dict(shift_nm_inverse_q=vertices,prediction_W=[min(pred),max(pred)]))
    if not pieces:
        return dict(status="inconsistent")
    def bounds(v):
        return [min(v),max(v)]
    points = [point for p in pieces for point in p["shift_nm_inverse_q"]]
    return dict(status="outer_only",pieces=pieces,source=request["source"],model_source=table["source"],
                shift_nm=bounds([x for x,z in points]),throughput=bounds([1/z for x,z in points]),
                prediction_W=bounds([v for p in pieces for v in p["prediction_W"]]))


if __name__ == "__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    print(json.dumps(identify(table,json.load(sys.stdin)),allow_nan=False))
