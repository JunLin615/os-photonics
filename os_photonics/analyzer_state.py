"""A common reflected polarization with constant or monitored total flux."""
from fractions import Fraction
from math import isfinite

from .analyzer_counts import _interval


_ZERO = (Fraction(0),)*3


def _dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def _add(x,y,t):
    return tuple(a+t*b for a,b in zip(x,y))


def _channel(records, full, dark, sign):
    # p = reciprocal full-beam signal, z = p * dark offset, f = port share.
    # Each interval requires p*low-f <= z <= p*high-f. Add the dark prior
    # as one more row with f=0. Eliminate z by comparing all pairs.
    rows = [(*dark, Fraction(0), _ZERO)]
    for axis,T,C in records:
        counts = T if sign == 1 else C
        rows.append((*counts, Fraction(1,2), tuple(sign*x/2 for x in axis)))
    bounds = [[],[]]
    for i in (0,1):
        bounds[i].append((1/full[1-i],_ZERO))
    cuts = []
    for low,_,a,u in rows:
        for _,high,b,v in rows:
            slope = low-high
            axis = _add(u,v,-1)
            if slope:
                bounds[int(slope>0)].append(((a-b)/slope,tuple(x/slope for x in axis)))
            elif axis != _ZERO or a < b:
                cuts.append((_add(_ZERO,axis,-1),a-b))

    def evaluate(state):
        # A crossed pair of active p bounds gives a separating plane.
        low,c,u = max((a+_dot(x,state),a,x) for a,x in bounds[0])
        high,d,v = min((a+_dot(x,state),a,x) for a,x in bounds[1])
        if low > high:
            return None,(_add(u,v,-1),d-c)
        z = max(low*L-a-_dot(x,state) for L,_,a,x in rows)
        return dict(full=float(1/low),dark=float(z/low)),None
    return cuts,evaluate


def _nearest(cuts,center=_ZERO,basis=()):
    # Project the origin onto the current affine subspace clipped by earlier
    # cuts. If a new cut excludes that optimum, the new optimum is on its
    # boundary by convexity. Each recursion fixes one independent normal.
    state = center
    for i,(axis,bound) in enumerate(cuts):
        if _dot(axis,state) <= bound:
            continue
        direction = axis
        for v in basis:
            direction = _add(direction,v,-_dot(v,direction)/_dot(v,v))
        norm = _dot(direction,direction)
        if not norm:
            return None
        point = _add(center,direction,(bound-_dot(axis,center))/norm)
        if _dot(point,point) > 1:
            return None
        state = _nearest(cuts[:i],point,basis+(direction,))
        if state is None:
            return None
    return state


def _solver(records,T,C):
    first,left = _channel(records,*T,1)
    second,right = _channel(records,*C,-1)
    cuts = list(dict.fromkeys(first+second))

    def solve(extra=()):
        # Reuse only fit-derived planes when changing the trial share.
        while True:
            state = _nearest([*extra,*cuts])
            if state is None:
                return None
            t,u = left(state)
            c,v = right(state)
            if u is None and v is None:
                return dict(stokes_quv=list(map(float,state)),T=t,C=c)
            cuts.extend(x for x in (u,v) if x is not None)
    return solve


def _axis(values):
    if (not isinstance(values,(list,tuple)) or len(values)!=3 or
            not all(type(x) in (int,float) and isfinite(x) for x in values)):
        raise ValueError("expected normalized analyzer Q,U,V")
    axis = tuple(Fraction(str(x)) for x in values)
    if _dot(axis,axis)>1:
        raise ValueError("analyzer degree must not exceed one")
    return axis


def _prediction(solve,axis,fit):
    ends = []
    witnesses = []
    for sign in (-1,1):
        good,bad = (Fraction(1),Fraction(0)) if sign<0 else (Fraction(0),Fraction(1))
        witness = fit
        normal = _add(_ZERO,axis,-sign)
        for _ in range(32):
            t = (good+bad)/2
            result = solve([(normal,sign*(1-2*t))])
            if result is None:
                bad = t
            else:
                good,witness = t,result
        ends.append(float(bad))
        witnesses.append(witness)
    return dict(share=ends,endpoints=witnesses)


def _monitored_solver(records,scale):
    # Let f and 1-f be the port shares. At one common unknown scale k,
    # each port's corrected counts require k*low <= flux*f <= k*high.
    # Enforce overlap with the monitor and with the other port.
    bounds = [[(scale[0],_ZERO)],[(scale[1],_ZERO)]]
    cuts = []
    for axis,(a,b),(c,d),(low,high),_ in records:
        # a*(1-f) <= d*f and c*f <= b*(1-f), also at f=0 or 1.
        cuts.append((_add(_ZERO,axis,-(a+d)),d-a))
        cuts.append((_add(_ZERO,axis,b+c),b-c))
        for L,H,sign in ((a,b,1),(c,d,-1)):
            if H:
                q = low/(2*H)
                bounds[0].append((q,_add(_ZERO,axis,sign*q)))
            else:
                cuts.append((_add(_ZERO,axis,sign),-1))
            if L:
                q = high/(2*L)
                bounds[1].append((q,_add(_ZERO,axis,sign*q)))

    def solve(extra=()):
        while True:
            state = _nearest([*extra,*cuts])
            if state is None:
                return None
            k,a,u = max((q+_dot(w,state),q,w) for q,w in bounds[0])
            limit,b,v = min((q+_dot(w,state),q,w) for q,w in bounds[1])
            if k>limit:
                cuts.append((_add(u,v,-1),b-a))
                continue
            frames = []
            for axis,T,C,(low,high),i in records:
                f = (1+_dot(axis,state))/2
                for share,(L,H) in ((f,T),(1-f,C)):
                    if share:
                        low,high = max(low,k*L/share),min(high,k*H/share)
                if low>high:
                    raise ArithmeticError("inconsistent monitor witness")
                frames.append(dict(index=i,monitor=[float(low),float(high)]))
            return dict(stokes_quv=list(map(float,state)),monitor_per_T=float(k),
                        frames=frames)
    return solve


def compare(*,source,full_T,full_C,dark_T,dark_C,readings):
    """Predict held analyzer shares for one stationary beam. See docs/res2.md."""
    T,C = (_interval(full_T),_interval(dark_T)),(_interval(full_C),_interval(dark_C))
    if min(T[0][0],C[0][0])<=0:
        raise ValueError("full-beam signals must be positive")
    return _compare(source,readings,lambda records:_solver(records,T,C))


def monitored(*,source,monitor_per_T,gain_ratio,readings):
    """Allow flux drift with a synchronous monitor and known relative gain."""
    scale = _interval(monitor_per_T)
    ratio = _interval([gain_ratio,gain_ratio])[0]
    if min(scale[0],ratio)<=0:
        raise ValueError("expected positive monitor scale and T/C gain ratio")
    return _compare(source,readings,lambda records:_monitored_solver(records,scale),ratio)


def _compare(source,readings,build,ratio=None):
    if (not isinstance(source,str) or not source.strip() or
            not isinstance(readings,list) or not 2<=len(readings)<=8 or
            {row["split"] for row in readings}!={"fit","holdout"}):
        raise ValueError("expected provenance and 2–8 fit and holdout rows")
    fit,held = [],[]
    for i,row in enumerate(readings):
        if row.get("saturated") is not False:
            return dict(source=source,status="unresolved",index=i,reason="unknown or clipped counts")
        record = (_axis(row["analyzer_quv"]),_interval(row["T"]),_interval(row["C"]))
        if ratio is not None:
            if row.get("synchronous") is not True:
                return dict(source=source,status="unresolved",index=i,reason="unsynchronized monitor")
            axis,T,C = record
            monitor = _interval(row["monitor"])
            if monitor[0]<=0 or min(T[0],C[0])<0:
                raise ValueError("expected positive monitor and nonnegative corrected signals")
            record = (axis,T,tuple(ratio*x for x in C),monitor,i)
        if row["split"]=="fit":
            fit.append(record)
        else:
            held.append((i,record))
    solve = build(fit)
    witness = solve()
    if witness is None:
        return dict(source=source,status="fit_mismatch")
    predictions = []
    for i,record in held:
        predicts = _prediction(solve,record[0],witness)
        single = build(fit+[record])()
        predictions.append(dict(index=i,not_excluded=single is not None,**predicts))
    joint = build(fit+[row for _,row in held])()
    return dict(source=source,status="not_excluded" if joint else "holdout_mismatch",
                fit_witness=witness,holdout=predictions,joint_witness=joint)


if __name__=="__main__":
    import json
    import sys
    args = json.load(sys.stdin)
    method = monitored if "monitor_per_T" in args else compare
    print(json.dumps(method(**args),allow_nan=False))
