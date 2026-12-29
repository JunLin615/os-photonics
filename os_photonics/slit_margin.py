"""Offline upper and lower limits on worst pump excess, all powers in watts."""
import json
import math
import sys
from bisect import bisect_right


def worst_gap(table, relative_nm):
    """Bound max(P(x) - limit*S(y)) for |x-y| <= relative_nm."""
    xgrid, ygrid = table["pump_shift_nm"], table["signal_shift_nm"]
    pump, signal = table["pump_W"], table["signal_W"]
    limit = table["limit"]
    ep, es = table["pump_error_W"], table["signal_error_W"]
    if (not isinstance(table["source"], str) or not table["source"].strip()
            or not all(type(v) in (int,float) and math.isfinite(v) and v >= 0
                       for v in [relative_nm, limit, ep, es])):
        raise ValueError("Invalid source, ratio or error bound")
    for grid, values in ((xgrid,pump),(ygrid,signal)):
        if (len(grid)<2 or len(grid)!=len(values) or
                not all(type(v) in (int,float) and math.isfinite(v) for v in [*grid,*values])
                or not all(a<b for a,b in zip(grid,grid[1:]))):
            raise ValueError("Require increasing shifts and finite powers")
    if ygrid[0]>xgrid[0]-relative_nm or ygrid[-1]<xgrid[-1]+relative_nm:
        return dict(status="unresolved",reason="signal_coverage")

    def value(grid, samples, x):
        i = min(len(grid)-2, max(0,bisect_right(grid,x)-1))
        t = (x-grid[i])/(grid[i+1]-grid[i])
        return (1-t)*samples[i]+t*samples[i+1]

    # Each clipped knot rectangle has affine objective. At every vertex
    # one coordinate is a knot, the other a knot or a strip boundary.
    def candidates():
        for i,x in enumerate(xgrid):
            for y in (x-relative_nm,x+relative_nm):
                yield pump[i]-limit*value(ygrid,signal,y),x,y
            for j,y in enumerate(ygrid):
                if abs(y-x)<=relative_nm:
                    yield pump[i]-limit*signal[j],x,y
        for j,y in enumerate(ygrid):
            for x in (y-relative_nm,y+relative_nm):
                if xgrid[0]<=x<=xgrid[-1]:
                    yield value(xgrid,pump,x)-limit*signal[j],x,y

    gap,x,y = max(candidates())
    radius = ep+limit*es
    lo,hi = gap-radius,gap+radius
    if not all(map(math.isfinite,(lo,hi))):
        raise ValueError("Unresolved power scale")
    status = "within" if hi<=0 else "exceeds_somewhere" if lo>0 else "unresolved"
    return dict(status=status,relative_nm=relative_nm,maximum_gap_W=[lo,hi],
                candidate_shift_nm=[x,y],source=table["source"])


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        table = json.load(stream)
    print(json.dumps(worst_gap(table,float(sys.argv[2])),allow_nan=False))
