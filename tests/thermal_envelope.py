"""Known interval on a uniform line of sources and incompatible joint bands."""
import numpy as np
from os_photonics.thermal_modes import envelope

p = [[x, .5, .5] for x in (.25, .5, .75, 1)]
args = dict(points_m=p, centers_m=p, power_W=[1, 2, 1, 0], deposited_W=[1, 2, 1, 0],
            origin_m=[0]*3, lengths_m=[1]*3, conductivity_W_mK=1, modes=[[0, 0, 0]],
            observations=[[0, 1, 0, 0], [1, 0, 1, 10]])
for limit, expected in [(None, [0, 1]), (.2, [.4, .6]), (0, [.5, .5])]:
    out = envelope(**args, l1_limit=limit, bands=[[.51, 1], [.51, 1]])
    for i, endpoints in enumerate(out["endpoints"]):
        for value, witness in zip(expected, endpoints):
            assert witness["status"] == "witness"
            assert witness["power_W"][-1] == 0
            np.testing.assert_allclose(witness["values"][i], value, atol=1e-13)
    assert out["joint"]["status"] == "infeasible_numeric"
assert envelope(**args, bands=[[.49, .55], [.4, .6]])["joint"]["status"] == "witness"
