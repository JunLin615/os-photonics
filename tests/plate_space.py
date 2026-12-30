"""Uniform air transmission and analytic Gaussian capture."""
from math import erf,sqrt
import numpy as np
from os_photonics.common_plate import gaussian_strip, response, scan

args = dict(wavelength_nm=500, angle_deg=0, polarization="p", substrate_n=1.,
            indices=[1.], nominal_nm=[100.], slope_nm_mm=[0], x_mm=[-1,1],
            centers_mm=[0], radius_mm=.5, weights=[1.], order=4)
for n in (4,16,64):
    line = gaussian_strip(**args, panels=n)
    y, _ = response(line,[10.])
    assert abs(y[0]-erf(2*sqrt(2))) <= line["spatial_error"]+1e-15
    box = scan(target=line, others=[line], thickness_nm=[0,1], panels=1, ceiling=.49)
    if box["status"] == "bounded":
        assert box["minimum"][0] <= .5 <= box["maximum"][1]
assert box["above"].all()
with np.testing.assert_raises(ValueError):
    gaussian_strip(**dict(args, slope_nm_mm=[101]), panels=4)
