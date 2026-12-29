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


def angular_envelope(model, mean_deg, relative_nm):
    """Shared unknown discrete mixture with one known mean incidence angle."""
    rows = model["cases"]
    if model.get("shared_incoherent_weights") is not True:
        return dict(status="unresolved",reason="unknown_angular_correlation")
    angles = [c["angle_deg"] for c in rows]
    if (not rows or not all(type(v) in (float,int) and math.isfinite(v) and abs(v)<90
                            for v in [mean_deg,*angles])
            or len(set(angles))!=len(rows)):
        raise ValueError("Expected distinct supported directions")
    keys = ("pump_shift_nm","signal_shift_nm","limit","slit_nm","pump_nm","signal_nm",
            "input_pump_sp_W","input_signal_sp_W","prescription")
    for row in rows:
        if any(row[k]!=rows[0][k] for k in keys):
            raise ValueError("Incompatible acquisition conditions")
        if worst_gap(row,relative_nm).get("reason"):
            return dict(status="unresolved",reason="signal_coverage")
    # Vertices of sum(w)=1, dot(w,angle)=mean, w>=0.
    trials = []
    for i,a in enumerate(angles):
        for j,b in enumerate(angles):
            if not (i==j and a==mean_deg or a<mean_deg<b):
                continue
            t = 0 if i==j else (mean_deg-a)/(b-a)
            def blend(x,y):
                return (1-t)*x+t*y
            curve = dict(rows[i])
            for k in ("pump_W","signal_W"):
                curve[k] = [blend(x,y) for x,y in zip(rows[i][k],rows[j][k])]
            for k in ("pump_error_W","signal_error_W"):
                curve[k] = blend(rows[i][k],rows[j][k])
            weights = [[a,1-t]] if i==j else [[a,1-t],[b,t]]
            trials.append(dict(worst_gap(curve,relative_nm),weights_deg=weights))
    if not trials:
        return dict(status="inconsistent",reason="unsupported_mean")
    low,high = [max(v["maximum_gap_W"][k] for v in trials) for k in (0,1)]
    status = "within" if high<=0 else "exceeds_somewhere" if low>0 else "unresolved"
    return dict(status=status,maximum_gap_W=[low,high],trials=trials,mean_deg=mean_deg)


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        table = json.load(stream)
    if sys.argv[2]=="--floor-W":
        result = alignment_budget(table,float(sys.argv[3]))
    elif sys.argv[2]=="--mean-deg":
        result = angular_envelope(table,float(sys.argv[3]),float(sys.argv[4]))
    else:
        result = worst_gap(table,float(sys.argv[2]))
    print(json.dumps(result,allow_nan=False))
