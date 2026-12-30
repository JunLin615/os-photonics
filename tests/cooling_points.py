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

# Independent superposition of steady switch-offs at both pulse ends.
history = [(0., .014, .5), (.006, .03, 1.2)]
offsets = [0., .001]
case = dict(**args, points_m=points, power_W=power, gates=gates)
actual = observe(**case, history=history, offsets_s=offsets)
for j, delay in enumerate(offsets):
    value = np.zeros(len(gates))
    for near, far, level in history:
        for sign, age in [(1, near), (-1, far)]:
            shifted = [(t+delay+age, d) for t, d in gates]
            value += sign*level*observe(**dict(case, gates=shifted))["rise_K"][:, j]
    np.testing.assert_allclose(actual["rise_K"][:, j], value, rtol=1e-11)
np.testing.assert_allclose(actual["tail_K"], 1.7*out["tail_K"])
for bad in [dict(history=[]), dict(history=[[1, 0, 1]]), dict(history=[[0, 1, -1]]),
            dict(offsets_s=[0]), dict(offsets_s=[0, np.nan]), dict(offsets_s=[-1, 0])]:
    with np.testing.assert_raises(ValueError):
        observe(**case, **bad)
