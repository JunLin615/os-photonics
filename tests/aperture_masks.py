"""Synthetic segmented finite stops with phase and polarization conversion."""
from math import isclose

from os_photonics.aperture_path import solve
from os_photonics.utilities import guide

case = guide("aperture_path")["example"]
first, last = case["steps"]
output = solve(**case)["steps"]
a, b, c = [0,0], [0,1], [.5,0]
mask = [[c]*3]*3


def run(**kwargs):
    return solve(**dict(case, steps=[first, dict(last, **kwargs)]))["steps"][1]


half = run(mask=mask)
assert isclose(half["detector"]["active_W"], output[1]["detector"]["active_W"]/4, rel_tol=1e-12)
assert half == run(jones=[[[[c,a],[a,c]]]*3]*3)
swap = run(jones=[[[[a,b],[c,a]]]*3]*3)
for j in range(3):
    for i in range(3):
        assert complex(*swap["screened_input"]["ex"][j][i]) == 1j*complex(
            *output[0]["plane"]["ey"][j][i])
        assert complex(*swap["screened_input"]["ey"][j][i]) == .5*complex(
            *output[0]["plane"]["ex"][j][i])

# A sign change across an even slit cancels its on-axis scalar signal.
plane = dict(wavelength_nm=500, dx_nm=100, dy_nm=100, field=[[[1,0],[1,0]]])
slit = dict(case, plane=plane, steps=[dict(last, mask=[[[1,0],[-1,0]]])],
            frame=dict(case["frame"], origin_nm=[-50,0,0]))
del slit["steps"][0]["detector"]
assert abs(complex(*solve(**slit)["steps"][0]["plane"]["field"][0][0])) < 1e-16
for invalid in (dict(mask=[[a]]), dict(jones=mask), dict(mask=mask,jones=mask)):
    try:
        run(**invalid)
    except ValueError:
        pass
    else:
        raise AssertionError(invalid)
