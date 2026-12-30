"""Compare bitset clipping against independent rational intersections."""
from fractions import Fraction as F
from itertools import combinations
from random import Random
from os_photonics.pupil_spectrometer import _clip_simplex
from os_photonics.pupil_meter_lines import _ratios


def intersect(rows,n):
    # Include sum(x)=1 as the last equation.
    a = [[F(v) for v in row]+[F(0)] for row in rows]+[[F(1)]*(n+1)]
    for i in range(n):
        k = next((j for j in range(i,n) if a[j][i]),None)
        if k is None:
            return
        a[i],a[k] = a[k],a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for j in range(n):
            if i!=j and a[j][i]:
                a[j] = [x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def check(cuts,n):
    domain = [tuple(-int(i==j) for i in range(n)) for j in range(n)]
    planes = domain+cuts
    expected = set()
    for rows in combinations(planes,n-1):
        x = intersect(rows,n)
        if x and all(sum(a*b for a,b in zip(row,x))<=0 for row in planes):
            expected.add(x)
    vertices = _clip_simplex(cuts,n)
    assert vertices==sorted(expected)
    curves = [([F(i-k,i+2) for i in range(n)],[F(1+k,i+3) for i in range(n)])
              for k in range(3)]
    direct = [sum(x*y for x,y in zip(v,a))/sum(x*y for x,y in zip(v,b))
              for v in vertices for a,b in curves]
    assert list(_ratios(curves,vertices))==direct


rng = Random(772)
for n in (5,6):
    a = tuple(range(-2,n-2))
    b = tuple(reversed(a))
    for case in ([a,a,b],[a,tuple(-v for v in a),b],[(1,)*n],
                 [(1,)+(0,)*(n-1),a,b],[(0,)*n,a,b]):
        check(case,n)
    for _ in range(4):
        check([tuple(F(rng.randint(-5,5),rng.randint(1,4)) for _ in range(n))
               for _ in range(4)],n)
print("All 18 rational vertex sets match")
