"""Bound two-order mutual coherence from linear temperature responses."""
from itertools import combinations, permutations
from math import hypot, isfinite, sqrt


def infer(*, source, independent_K, real_K, imaginary_K, readings_K, holdout):
    """Fit stationarity on a unit disk with one unknown common thermometer zero.

    Each reading is (flat cell index, reported K, absolute error K).
    The three response arrays are absolute temperatures at degrees 0, 1, i.
    The holdout prediction excludes the thermometer zero.
    """
    rows,h,k = _constraints(source,independent_K,real_K,imaginary_K,readings_K,holdout)
    points = [(0.,0.),(1.,0.),(-1.,0.),(0.,1.),(0.,-1.)]
    if hypot(h,k):
        points.extend((s*h/hypot(h,k),s*k/hypot(h,k)) for s in (-1,1))
    points.extend(_vertices(rows))
    candidates = [(x,y) for x,y in points if _inside(rows,x,y)]
    if not candidates:
        return dict(source=source,status="no_witness")
    def span(values):
        return [min(values),max(values)]
    x,y = zip(*candidates)
    predicted = [independent_K[holdout]+a*h+b*k for a,b in candidates]
    return dict(status="feasible",source=source,real=span(x),imaginary=span(y),
                holdout=holdout,temperature_K=span(predicted),
                witnesses=[candidates[predicted.index(t)] for t in span(predicted)])


def _inside(rows,x,y):
    return hypot(x,y)<=1+1e-12 and all(a*x+b*y<=c+1e-12 for a,b,c in rows)


def _constraints(source,independent_K,real_K,imaginary_K,readings_K,holdout):
    n = len(independent_K)
    if not (isinstance(source,str) and source.strip() and
            all(len(row)==n and all(isfinite(v) and v>0 for v in row)
                for row in (independent_K,real_K,imaginary_K)) and
            type(holdout)==int and 0<=holdout<n and 1<=len(readings_K)<=12 and
            all(type(i)==int and 0<=i<n and i!=holdout and
                isfinite(t) and t>0 and isfinite(e) and e>=0 for i,t,e in readings_K)):
        raise ValueError("expected labeled responses, bounded readings and withheld cell")
    def gradient(i):
        return real_K[i]-independent_K[i],imaginary_K[i]-independent_K[i]
    # All per-reading zero intervals must intersect. Each lower bound
    # must therefore be below every upper bound, in both directions.
    rows = []
    for (i,t,e),(j,u,f) in permutations(readings_K,2):
        x,y = gradient(i)
        a,b = gradient(j)
        rows.append((x-a,y-b,(t-independent_K[i])-(u-independent_K[j])+e+f))
    return rows,*gradient(holdout)


def registered(*, source, independent_K, real_K, imaginary_K, readings_K, holdout,
               period_nm, order_difference, reference_K=None):
    """Undo a shared lateral shift using a separate known +1 coherence scan.

    Each scan may have its own unknown thermometer zero. Offset is reported
    modulo one fringe, positive toward increasing x. Without reference data
    the direction of the complex degree is completely unconstrained.
    """
    from math import acos, atan2, cos, sin, pi, tau
    if not (type(order_difference)==int and order_difference and
            isfinite(period_nm) and period_nm>0):
        raise ValueError("expected a positive period and signed nonzero order difference")
    args = source,independent_K,real_K,imaginary_K
    rows,_,_ = _constraints(*args,readings_K,holdout)
    ref = [] if reference_K is None else _constraints(*args,reference_K,holdout)[0]
    # Γ_apparent = Γ exp(i angle). Calibrate angle from the unit circle.
    cuts = {-pi,pi}
    for a,b,c in ref:
        r = hypot(a,b)
        if r and abs(c)<=r+1e-12:
            for sign in (-1,1):
                theta = atan2(b,a)+sign*acos(max(-1.,min(1.,c/r)))
                cuts.add((theta+pi)%tau-pi)
    edges = sorted(cuts)
    def allowed(t):
        return _inside(ref,cos(t),sin(t))
    arcs = []
    for j,t in enumerate(edges):
        if allowed(t) and (not arcs or t>arcs[-1][1]):
            arcs.append([t,t])
        if j+1<len(edges) and allowed((t+edges[j+1])/2):
            if arcs and t==arcs[-1][1]:
                arcs[-1][1] = edges[j+1]
            else:
                arcs.append([t,edges[j+1]])
    apparent = infer(source=source,independent_K=independent_K,real_K=real_K,
                     imaginary_K=imaginary_K,readings_K=readings_K,holdout=holdout)
    if not arcs or apparent["status"]!="feasible":
        return dict(source=source,status="no_witness")
    scale = period_nm/(tau*order_difference)
    offsets = sorted(sorted((a*scale,b*scale)) for a,b in arcs)
    # Extremize each projection at arc endpoints and at alignments
    # with polygon vertices or the feasible boundary of the unit disk.
    vertices = _vertices(rows)
    def support(direction):
        values = []
        for left,right in arcs:
            for theta in (left,right):
                a,b = cos(theta+direction),sin(theta+direction)
                if _inside(rows,a,b):
                    return 1.
                values.extend(a*x+b*y for x,y in vertices)
            for x,y in vertices:
                delta = (atan2(y,x)-direction-left)%tau
                if delta<=right-left:
                    values.append(hypot(x,y))
        return max(values)
    return dict(source=source,status="feasible",offset_nm=offsets,apparent=apparent,
                real=[-support(pi),support(0.)],imaginary=[-support(-pi/2),support(pi/2)])


def _vertices(rows):
    points = [(0.,0.)]
    for a,b,c in rows:
        r = hypot(a,b)
        if r and abs(c)<=r+1e-12:
            u,v,d = a/r,b/r,max(-1.,min(1.,c/r))
            for s in (-1,1):
                t = s*sqrt(max(0.,1-d*d))
                points.append((d*u-t*v,d*v+t*u))
    for (a,b,c),(d,e,f) in combinations(rows,2):
        det = a*e-b*d
        if det:
            points.append(((c*e-b*f)/det,(a*f-c*d)/det))
    return [(x,y) for x,y in points if _inside(rows,x,y)]
