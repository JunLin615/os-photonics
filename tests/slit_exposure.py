"""Exposure design checks with analytic solutions and a finite-grid oracle."""
from itertools import product
from math import sqrt
from os_photonics.slit_exposure import allocate, frames
from os_photonics.utilities import guide

assert len(frames(guide("slit_counter")["example"]))==18
for c,budget,expected in [([0,0],6,[3,3]),([1,8],5,[1,4]),([1,0,0],10,[6,2,2]),
                          ([100,0,1,1],11,[6,1,2,2])]:
    out = allocate(c,budget,1,6)
    assert max(abs(x-y) for x,y in zip(out,expected))<1e-12
for c in product((0,1,4,20),repeat=3):
    def cost(x):
        return sum(v/sqrt(n) for v,n in zip(c,x))
    for budget in range(3,16):
        x = allocate(c,budget,1,5)
        assert abs(sum(x)-budget)<1e-12 and min(x)>=1 and max(x)<=5
        assert cost(x)<=min(cost(y) for y in product(range(1,6),repeat=3) if sum(y)==budget)+1e-12
for args in [([],1,1,2),([0],3,1,2),([1],1,0,2),([float("nan")],1,1,2),([-1],1,1,2)]:
    try:
        allocate(*args)
    except ValueError:
        continue
    raise AssertionError(args)

from os_photonics.slit_exposure import minimax

# For nonoverlapping objectives, minimizing the worst ratio forces both
# reference scales to stay fixed, independently of the two rates.
out = minimax([2,0],[0,30],[4,6],[3,2],1,8)
assert abs(out["dual"]-1)<1e-12 and max(out["relative"])==1
for a,b in [([1,0,2],[0,1,1]),([1,1,1],[4,4,4]),([1,0,0],[100,0,1])]:
    rates = [1,2,3]
    q = minimax(a,b,[2,3,4],rates,1,5)
    assert abs(sum(r*x for r,x in zip(rates,q["exposure"]))-20)<1e-12
    assert abs(max(q["relative"])-q["dual"])<1e-10
    for row,proxy in zip((a,b),q["relative"]):
        def direct(x):
            return sum(v/sqrt(n) for n,v in zip(x,row))
        assert abs(direct(q["exposure"])/direct([2,3,4])-proxy)<1e-12
for rates in ([1], [1,0], [1,float("inf")]):
    try:
        allocate([1,1],5,1,5,rates=rates)
    except ValueError:
        continue
    raise AssertionError(rates)
