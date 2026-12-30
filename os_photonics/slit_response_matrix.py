"""Piecewise constant complex field response over each finite angular slit."""
from math import cos, sin, radians, isfinite
from .complex_gain import _pair, _real


def inverse(angles,half_deg,*,edges,weights,radius):
    """Return an approximate left inverse, its defect and angular error bounds."""
    n = len(angles)
    if (not 2<=len(edges)<=257 or edges[0]!=-1 or edges[-1]!=1
            or any(_real(a)>=_real(b) for a,b in zip(edges,edges[1:]))
            or len(weights)!=n or _real(radius)<0
            or any(len(row)!=len(edges)-1 for row in weights)):
        raise ValueError("expected increasing slit edges and complex integrated bin weights")
    rows = [[complex(*_pair(w)) for w in r] for r in weights]
    def entry(t,row,m):
        total = 0j
        for a,b,w in zip(edges,edges[1:],row):
            u = radians(m*(t+half_deg*(a+b)/2))
            v = radians(m*half_deg*(b-a)/2)
            total += w*cos(u)*(sin(v)/v if v else 1.)
        return total
    B = [[entry(t,row,m) for m in range(n)] for t,row in zip(angles,rows)]
    A = [row+[float(i==k) for k in range(n)] for i,row in enumerate(B)]
    for i in range(n):
        j = max(range(i,n),key=lambda j:abs(A[j][i]))
        A[j],A[i] = A[i],A[j]
        pivot = A[i][i]
        if not abs(pivot)>0:
            return None
        A[i] = [v/pivot for v in A[i]]
        for j in range(n):
            if j!=i:
                A[j] = [v-A[j][i]*w for v,w in zip(A[j],A[i])]
    D = [row[n:] for row in A]
    defect = max(sum(abs((i==j)-sum(x*y for x,y in zip(row,col)))
                     for j,col in enumerate(zip(*B))) for i,row in enumerate(D))
    norm = max(sum(map(abs,row)) for row in D)
    contraction = defect+n*radius*norm
    if not isfinite(contraction) or contraction>=1:
        return None
    return D,dict(inverse_norm=norm,inverse_defect=defect,contraction=contraction,
                  mass_bound=max(sum(map(abs,row)) for row in rows)+radius,radius=radius)
