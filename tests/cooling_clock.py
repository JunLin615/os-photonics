"""Compare grouped modes and Taylor transfer against direct point temperatures."""
import numpy as np
from os_photonics.cooling_clock import prepare, envelope, deviation
from os_photonics.cooling_points import observe

data = dict(length_m=1., capacity_J_m3K=2., conductivity_W_mK=2., power_W=[.2, .1],
            points_m=[[.25, .38, .7], [.2, .45, .5]], order=22,
            receivers_m=[[[0., .4], [.2, .8], [.7, 1.]], [[.2, .7], [.1, .5], [0., .15]]])
gates = np.array([[.01, 0.], [.02, .003]])
delays = np.array([.002, .003])
history = np.array([[0., .012, 1.], [.015, .1, .4]])
model = envelope(prepared=prepare(**data), history=history, gates=gates, offsets_s=delays, radius=.03)
for shift in (-.03, -.01, 0., .03):
    f = 1+shift
    y = observe(**data, gates=gates*f, offsets_s=delays*f, history=history*[f, f, 1.])
    estimate = model["coeff"]@(shift**np.arange(6))
    estimate[1] /= f
    assert np.all(abs(y["rise_K"]-estimate) <= model["error_K"]+y["tail_K"]+1e-14)
    assert np.all(abs(y["rise_K"]-model["coeff"][..., 0]) <= deviation(model)+y["tail_K"]+1e-14)
np.testing.assert_array_equal(deviation(model, model), 2*model["error_K"])
