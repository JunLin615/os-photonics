"""Fixed support and a unique redistribution with a known L1 minimum."""
import numpy as np
from os_photonics.thermal_modes import match

points = [[.5, .5, z] for z in (.25, .5, .75, 1.)]
box = dict(origin_m=[0]*3, lengths_m=[1]*3, conductivity_W_mK=1, modes=[[0, 0, 0]])
for scale in (1., 1e-14):
    out = match(**box, points_m=points, power_W=np.array([.25, .5, .25, 0])*scale,
                centers_m=points, deposited_W=np.array([.4, .2, .4, 0])*scale)
    assert out["status"] == "matched" and out["power_W"][-1] == 0
    np.testing.assert_allclose(out["power_W"]/scale, [.25, .5, .25, 0])
    np.testing.assert_allclose(out["relative_l1"], .6)
    impossible = match(**box, points_m=points, power_W=np.array([.25, .5, .25, 0])*scale,
                       centers_m=points, deposited_W=[0, scale, 0, 0])
    assert impossible == dict(status="infeasible_numeric")
