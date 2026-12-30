from fractions import Fraction as F
from itertools import combinations,product
from os_photonics.delay_curve import solve

# Exact independent 3D half-space vertices for one winding.
freq = [-2,-1,0,2]
phase = [F(1,100),F(2,100),F(3,100),F(6,100)]
args = dict(frequency_Hz=[10+x for x in freq], center_Hz=10, phase_turns=phase,
            radius_turns=[.01]*4, delay_s=[-.05,.05], slope_s_per_Hz=[-.05,.05], budget=100)
row = solve(**args)
assert len(row["branches"]) == 1
planes = []
for x,p in zip(freq,phase):
    for sign in (-1,1):
        planes.append((sign,sign*x,F(sign*x*x,2),sign*p+F(1,100)))


def det(a,b,c):
    return sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))


points = set()
for rows in combinations(planes,3):
    x,y,z,b = list(zip(*rows))
    d = det(x,y,z)
    if d:
        p = [F(v)/d for v in (det(b,y,z),det(x,b,z),det(x,y,b))]
        if all(sum(a*u for a,u in zip(r,p))<=r[-1] for r in planes):
            points.add(tuple(p[1:]))
corners = [tuple(map(F,v)) for v in row["branches"][0]["vertices"]]
assert set(corners) <= points
for i,j in product(range(-5,6),repeat=2):
    assert max(i*x+j*y for x,y in points)==max(i*x+j*y for x,y in corners)
assert solve(**dict(args,budget=1))["status"]=="unresolved"
assert solve(**dict(args,radius_turns=[.5]*4))["status"]=="unresolved"
assert solve(**dict(args,slope_s_per_Hz=[0,0],radius_turns=[0]*4))["status"]=="excluded"
