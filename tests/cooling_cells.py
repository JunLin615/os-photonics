"""Conservative deposition and independent box receiver response."""
import numpy as np
from os_photonics.cooling_cells import deposit
from os_photonics.cooling_points import observe
from os_photonics.cooling_receiver import response

args = dict(points_m=[[.27,.53,.63]], power_W=[.2], length_m=1., cells=8)
boxes = deposit(**args, method="linear")
assert abs(boxes.pop("power_error_W")) < 1e-15
assert np.linalg.norm(boxes.pop("centroid_shift_m")) < 1e-15
case = dict(receivers_m=[[[.1,.4],[.2,.7],[.4,.9]]], order=24, length_m=1.,
            capacity_J_m3K=1., conductivity_W_mK=1.)
y = observe(**case, **boxes, gates=[[.01,.002]])
src = boxes["points_m"][...,None]+boxes["widths_m"][...,None]*np.array([-.5,.5])
z = response(**case, sources_m=src, time_s=.01, duration_s=.002)
np.testing.assert_allclose(y["rise_K"][0], z["response_K_W"]@boxes["power_W"], rtol=1e-13)
with np.testing.assert_raises(ValueError):
    deposit(**dict(args, points_m=[[0,.2,.3]]), method="linear")
with np.testing.assert_raises(ValueError):
    observe(**case, **dict(boxes, widths_m=np.ones_like(boxes["points_m"])), gates=[[.01,0]])
