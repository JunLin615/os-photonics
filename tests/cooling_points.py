"""Compare direct point moments with shrinking boxes at two delays."""
import numpy as np
from os_photonics.cooling_points import observe
from os_photonics.cooling_receiver import response

args = dict(length_m=1., conductivity_W_mK=2., capacity_J_m3K=2., order=24,
            receivers_m=[[[0., .45], [.24, .7], [.875, 1.]], [[.1, .6], [0., .5], [0., .1]]])
points = np.array([[.25, .27, .6], [.52, .8, .48]])
power = [1., .2]
gates = [(.007, 0.), (.02, .012)]
out = observe(**args, points_m=points, power_W=power, gates=gates)
for i, (delay, width) in enumerate(gates):
    boxes = points[..., None]+np.array([-1e-7, 1e-7])
    data = response(**args, sources_m=boxes, time_s=delay, duration_s=width)
    np.testing.assert_allclose(data["response_K_W"]@power, out["rise_K"][i], rtol=1e-11)
    np.testing.assert_allclose(data["tail_K_W"]@power, out["tail_K"][i], rtol=1e-12)
