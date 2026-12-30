"""A mixed assignment beats both vertices for opposite fringe phases."""
import numpy as np
from os_photonics.plate_minimax import minimax

def fringe(r):
    return dict(loop=np.array([r]), mass=np.array([.25]), rate=np.pi)

signal = (fringe(0),fringe(0))
case = dict(pairs=[(fringe(.5),fringe(-.5)),signal],powers=[1,1],left_power=1,
            left_bounds=[[0,1]]*2, thickness_nm=[0,1], panels=512)
r = minimax(**case)
# Endpoint pump values are 1 and 1/9. Their equal mixture is convex in
# cos(pi h), so the two endpoints realize the minimum worst share.
optimum = (5/9)/(5/9+.25)
assert r["interval"][0] <= optimum <= r["interval"][1] < min(r["vertex_upper"])
np.testing.assert_allclose(r["left"], [.5,.5],atol=1e-8)
assert len(r["dual"]) == 2
assert minimax(**dict(case,panels=1))["status"] == "unresolved"
