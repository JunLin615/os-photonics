"""Bound two-order mutual coherence from linear temperature responses."""
from itertools import combinations, permutations
from math import hypot, isfinite, sqrt


def infer(*, source, independent_K, real_K, imaginary_K, readings_K, holdout):
    """Fit stationarity on a unit disk with one unknown common thermometer zero.

    Each reading is (flat cell index, reported K, absolute error K).
    The three response arrays are absolute temperatures at degrees 0, 1, i.
    The holdout prediction excludes the thermometer zero.
    """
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
    h,k = gradient(holdout)
    points = [(0.,0.),(1.,0.),(-1.,0.),(0.,1.),(0.,-1.)]
    if hypot(h,k):
        points.extend((s*h/hypot(h,k),s*k/hypot(h,k)) for s in (-1,1))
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
    candidates = [(x,y) for x,y in points if hypot(x,y)<=1+1e-12 and
                  all(a*x+b*y<=c+1e-12 for a,b,c in rows)]
    if not candidates:
        return dict(source=source,status="no_witness")
    def span(values):
        return [min(values),max(values)]
    x,y = zip(*candidates)
    predicted = [independent_K[holdout]+a*h+b*k for a,b in candidates]
    return dict(status="feasible",source=source,real=span(x),imaginary=span(y),
                holdout=holdout,temperature_K=span(predicted),
                witnesses=[candidates[predicted.index(t)] for t in span(predicted)])
