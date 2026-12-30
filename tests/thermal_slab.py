"""Piecewise integral, eigenfunction series and fixed-face checks."""
import numpy as np
from os_photonics.thermal_slab import observe

# For uniform generation over H, T(x) = P H/(A k) * (x - x²/2), x=z/H.
bands = np.array([[0., 1.], [.1, .4], [.5, .75], [.7, .98]])
args = dict(depth_m=[1.], widths_m=2., power_W=[6.], height_m=2., area_m2=3.,
            conductivity_W_mK=4., slabs_m=bands*2, orders=(1, 7, 19, 128))
result = observe(**args)
truth = (np.diff(bands**2/2-bands**3/6)/np.diff(bands)).ravel()
np.testing.assert_allclose(result["rise_K"], truth, atol=1e-15, rtol=1e-14)
for n in args["orders"]:
    assert np.all(abs(result["series_K"][n]-truth) < result["tail_K"][n])

# Reciprocity with a slab as source, one point load and two boundary loads.
points = observe(**dict(args, depth_m=[0, .5, 2], power_W=[7, 6, 3], widths_m=0.))
a, b = bands.T
expected = [.25-.25**2/2, .25-(.25-.1)**2/.6, .25, .25]
np.testing.assert_allclose(points["rise_K"], expected+(a+b)/4, atol=1e-15, rtol=1e-14)
for change in (dict(widths_m=2.1), dict(orders=(-1,)), dict(slabs_m=[[1., 1.]]),
               dict(area_m2=0.), dict(power_W=[-1]), dict(depth_m=[np.nan])):
    try:
        observe(**dict(args, **change))
    except ValueError:
        continue
    raise AssertionError(change)
