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


def alignment_budget(table, minimum_signal_W):
    """Bracket the largest usable integer-nm relative shift within coverage."""
    if (type(minimum_signal_W) not in (float,int) or
            not math.isfinite(minimum_signal_W) or minimum_signal_W < 0):
        raise ValueError("Need nonnegative signal requirement")
    # A constant competing curve makes the same strip maximizer find
    # minimum signal over every reachable coordinate, including endpoints.
    floor = dict(table,pump_W=[minimum_signal_W]*len(table["pump_W"]),
                 pump_error_W=0.,limit=1.)

    def inspect(radius):
        leak = worst_gap(table,radius)
        light = worst_gap(floor,radius)
        states = [leak["status"], light["status"]]
        if "exceeds_somewhere" in states:
            state = "fails_somewhere"
        elif states == ["within","within"]:
            state = "within"
        else:
            state = "unresolved"
        return dict(status=state,relative_nm=radius,leak_excess=leak,signal_shortfall=light)

    origin = inspect(0)
    if "reason" in origin["leak_excess"]:
        return dict(status="unresolved",reason="signal_coverage")
    x,y = table["pump_shift_nm"], table["signal_shift_nm"]
    coverage = math.floor(min(x[0]-y[0],y[-1]-x[-1]))
    if coverage>2**52:
        raise ValueError("Rebase shift coordinates")
    # Increasing the radius only expands the set of admissible shift pairs.
    # Search the two predicates separately so an uncertainty band survives.
    def first(predicate):
        lo,hi = -1,coverage+1
        while hi-lo>1:
            mid = (lo+hi)//2
            if predicate(inspect(mid)["status"]):
                hi = mid
            else:
                lo = mid
        return hi

    last = first(lambda s:s!="within")-1
    failure = first(lambda s:s=="fails_somewhere")
    return dict(minimum_signal_W=minimum_signal_W,coverage_nm=coverage,
                last_within=inspect(last) if last>=0 else None,
                first_failure=inspect(failure) if failure<=coverage else None,
                unresolved_integer_nm=[last+1,failure-1] if failure>last+1 else None)


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        table = json.load(stream)
    if sys.argv[2]=="--floor-W":
        result = alignment_budget(table,float(sys.argv[3]))
    else:
        result = worst_gap(table,float(sys.argv[2]))
    print(json.dumps(result,allow_nan=False))
