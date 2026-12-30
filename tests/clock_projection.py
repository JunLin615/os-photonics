import numpy as np
from os_photonics.clock_hull import forecast

# One gate cancels its denominator, another crosses zero.
model = dict(coeff=np.array([[[1., 1.]], [[0., 1.]]]), divided=np.array([True, False]),
             radius=.5, error_K=np.zeros((2, 1)))
r = forecast(model=model, boxes=[[-.5, 0., 1., 2.], [0., .5, 3., 4.]], panels=8)
assert r.tolist() == [[[1., 4.]], [[-1., 2.]]]
