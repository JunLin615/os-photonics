"""Exact moment cancellation and invalid alignment."""
import numpy as np
from os_photonics.cell_recovery import spatial_error, weights
from os_photonics.utilities import guide

for factors in ((1,6), (1,6,11), (2,5,9)):
    w = weights(factors)
    assert sum(w) == 1
    for j in range(2, len(w)+1):
        assert sum(v/r**j for v,r in zip(w, factors)) == 0

case = guide("cooling_points")["example"]
case.pop("source")
case.pop("points_m")
case.update(fractions=[[".3",".5",".4"],[".7",".5",".6"]],
            activation_s=4e-9, tau_s=5e-9, cells=16)
bound = spatial_error(**case, factors=(1,6,11))
assert np.all(bound[0] == 0) and np.all(bound[1:] > 0)
with np.testing.assert_raises(ValueError):
    spatial_error(**case, factors=(1,2,3))
