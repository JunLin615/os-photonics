import numpy as np
from os_photonics.clock_hull import forecast

# One gate cancels its denominator, another crosses zero.
model = dict(coeff=np.array([[[1., 1.]], [[0., 1.]]]), divided=np.array([True, False]),
             radius=.5, error_K=np.zeros((2, 1)))
r = forecast(model=model, boxes=[[-.5, 0., 1., 2.], [0., .5, 3., 4.]], panels=8)
assert r.tolist() == [[[1., 4.]], [[-1., 2.]]]

from os_photonics.clock_hull import batch_forecast

rng = np.random.default_rng(619)
model.update(coeff=rng.normal(size=(2, 1, 6)), error_K=np.full((2, 1), .001))
boxes = [sorted(rng.uniform(-.5, .5, 2))+sorted(rng.uniform(0., 2., 2)) for _ in range(517)]
np.testing.assert_allclose(batch_forecast(model=model, boxes=boxes), forecast(model=model, boxes=boxes),
                           atol=1e-14, rtol=1e-14)
