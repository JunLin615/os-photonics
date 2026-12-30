"""Exact cardinal moments plus the independent uniform cell displacement."""
from fractions import Fraction as F
import numpy as np
from os_photonics.cooling_cells import _spline, deposit

for j in range(33):
    t = F(j,32)
    w = _spline(t)
    assert min(w) >= 0 and sum(w) == 1
    def moment(n):
        return sum(v*(k-t)**n for k,v in zip((-1,0,1,2), w))
    assert moment(1) == moment(3) == 0
    assert moment(2) == F(1,3)
    assert moment(4) == F(1,3)-t*t*(1-t)**2
    assert moment(4)+6*moment(2)/12+F(1,80) <= F(41,80)

for x in (.1875,.26,.8125):
    row = deposit(points_m=[[x]*3], power_W=[1], length_m=1, cells=8, method="cubic")
    assert np.all(row["power_W"] >= 0) and abs(row["power_error_W"]) < 1e-14
    assert np.max(abs(row["centroid_shift_m"])) < 1e-14
with np.testing.assert_raises(ValueError):
    deposit(points_m=[[.1]*3], power_W=[1], length_m=1, cells=8, method="cubic")
