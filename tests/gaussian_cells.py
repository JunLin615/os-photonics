from fractions import Fraction as F
from math import comb
import numpy as np
from os_photonics.cooling_cells import _HALF, deposit

# Expand the Bernstein table as polynomials and check the central moments.
table = _HALF+tuple(r[::-1] for r in _HALF[::-1])
assert min(map(min,table))>=0
for m,expected in enumerate((1,0,F(1,2),0,F(3,4),0,None)):
    power = [F(0)]*(6+m)
    for i,row in enumerate(table,-2):
        for k,weight in enumerate(row):
            for j in range(6-k):
                w = F(weight*comb(5,k)*comb(5-k,j)*(-1)**j,2400)
                for l in range(m+1):
                    power[k+j+l] += w*comb(m,l)*i**(m-l)*(-1)**l
    if m<6:
        assert power == [expected]+[0]*(5+m)
    else:
        assert not any(power[7:])
        coeff = [sum(power[k]*F(comb(j,k),comb(6,k)) for k in range(j+1)) for j in range(7)]
        assert max(coeff) == F(83,40)
for x in (2.5, 2.501, 5.76, 7.5):
    row = deposit(points_m=[[x,4,7.5]],power_W=[3],length_m=10,cells=10,method="gaussian5")
    assert min(row["power_W"])>=0 and abs(row["power_error_W"])<1e-14
    assert np.max(abs(row["centroid_shift_m"]))<1e-13
    assert np.all((row["points_m"]>=.5)&(row["points_m"]<=9.5))

from os_photonics.cell_recovery import weights

for factors in ((1,2,4),(5,3,12),(3,1,2)):
    coeff = weights(factors,even=True)
    assert sum(coeff)==1
    for power in (2,4):
        assert sum(w/r**power for r,w in zip(factors,coeff))==0
assert weights((1,2,4),even=True)==[F(1,45),F(-20,45),F(64,45)]
assert F(83,40)+15*F(3,4)/12+15*F(1,2)/80+F(1,448)<F(25,8)
