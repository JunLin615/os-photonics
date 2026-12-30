"""Dyadic known phases including a silent difference and equal weights."""
from fractions import Fraction
from os_photonics.jones_invariant import screen

for a, b in ((2, -3), (1, 1), (0, 0), (-4, 3)):
    for i in range(17):
        w = i/16
        data = dict(quantity="net_W", values=[7+a, 7+b, 7-a, 7-b], errors=[0]*4,
                    observations=[[0, 7+w*a+(1-w)*b, 0], [1, 7+(1-w)*a+w*b, 0]])
        result = screen(channels=[data], plateau_weight=.5, weight_radius=.5)
        lo, hi = map(Fraction, result["squared_imbalance"])
        assert result["status"] == "unresolved"
        assert lo <= (2*w-1)**2 <= hi
        if a != b:
            assert lo == hi
            status = screen(channels=[data], plateau_weight=.5, weight_radius=0)["status"]
            assert (status == "incompatible") == (w != .5)
bad = dict(data, values=[1, 2, 3, 4])
assert screen(channels=[bad], plateau_weight=.5, weight_radius=0)["status"] == "incompatible"
