from fractions import Fraction as F
from itertools import combinations
from os_photonics.cell_recovery import allocate

levels = [21,6,18,14,9,11]
for cap in (1,2,4,10):
    for budget in (900,6000,20000):
        row = allocate(candidates=levels,max_cells=budget,max_amplification=cap)
        accepted = []
        for grids in combinations(levels,3):
            if sum(n**3 for n in grids)>budget:
                continue
            # Solve the three moment equations after eliminating the last weight.
            a,b,c = [F(1,n*n) for n in grids]
            x = b*c/((a-b)*(a-c))
            y = (-c-x*(a-c))/(b-c)
            w = [x,y,1-x-y]
            if sum(map(abs,w))<=cap:
                accepted.append(sum(abs(t)/n**6 for t,n in zip(w,grids)))
        if accepted:
            assert row["scale"]==min(accepted)
        else:
            assert row is None
