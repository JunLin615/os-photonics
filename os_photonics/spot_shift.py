"""Minimum change of the total left power for three equally powered lines."""
from fractions import Fraction as F
from itertools import combinations


def _det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def _corners(rows):
    for triple in combinations(rows,3):
        normals,rhs = zip(*triple)
        cols = list(zip(*normals))
        d = _det(*cols)
        if d:
            x = tuple(_det(*cols[:i],rhs,*cols[i+1:])/d for i in range(3))
            if all(sum(v*w for v,w in zip(x,a)) <= b for a,b in rows):
                yield x


def _endpoint(rows, choose):
    """Add violated conditions until the relaxed optimum works for all rows."""
    active = rows[:6]
    while True:
        vertex = choose(_corners(active),key=sum,default=None)
        if vertex is None:
            return None
        def excess(row):
            normal, rhs = row
            return sum(c*v for c,v in zip(normal,vertex))-rhs
        worst = max(rows,key=excess)
        if excess(worst) <= 0:
            return vertex
        active.append(worst)


def allocation(*, cases, weights, ceiling, signal_floor, left_fraction=F(1,2), error=0):
    """Return a common left vector, treating the input transmissions as exact."""
    w = list(map(F,weights))
    cap, floor, target = map(F,(ceiling,signal_floor,left_fraction))
    if (len(w) != 3 or min(w) <= 0 or not cases or not 0 < cap < 1
            or not 0 < floor <= 1 or not 0 <= target <= 1):
        raise ValueError("expected three lines, positive weights and physical limits")
    error = F(error)
    if not 0 <= error <= 1:
        raise ValueError("need absolute transmission error in [0,1]")
    rows = []
    for i in range(3):
        for sign in (-1,1):
            rows.append(([F(sign*(j==i)) for j in range(3)], F(sign>0)))
    for case in cases:
        if len(case) != 3 or any(len(pair)!=2 for pair in case):
            raise ValueError("expected three left/right transmissions")
        a,b = [list(map(F,v)) for v in zip(*case)]
        if not all(0 <= v <= 1 for v in a+b):
            raise ValueError("invalid transmission")
        # Independent absolute radii: the same adversary minimizes
        # throughput and maximizes the primary fraction.
        for side in (a,b):
            side[0] = min(F(1),side[0]+error)
            for j in (1,2):
                side[j] = max(F(0),side[j]-error)
        for k,limit in (([w[0]*(1-cap),-w[1]*cap,-w[2]*cap],0),([0,-1,-1],-2*floor)):
            rows.append(([s*(x-y) for s,x,y in zip(k,a,b)],limit-sum(s*y for s,y in zip(k,b))))
    lo = _endpoint(rows,min)
    if lo is None:
        return dict(status="infeasible")
    hi = _endpoint(rows,max)
    lower,upper = sum(lo)/3,sum(hi)/3
    closest = max(lower,min(upper,target))
    u = (closest-lower)/(upper-lower) if lower < upper else F(0)
    solution = [a+u*(b-a) for a,b in zip(lo,hi)]
    return dict(status="computed",interval=[lower,upper],left=solution,change=closest-target)
