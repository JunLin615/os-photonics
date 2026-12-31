from math import isclose
from os_photonics.finite_aperture import solve
from os_photonics.utilities import guide

case = guide("finite_aperture")["example"]
plane = case["plane"]
plane.update(ex=plane.pop("field"), ey=[[[0,1]]], field_unit_v_m=2)
case.update(subcells=6, shape=[1,1], target_origin_nm=[0,0])
sensor = dict(shape=[1,2], center_nm=[0,0], pitch_nm=[400,400], samples_per_axis=2)
r = solve(**case, detector=sensor)["detector"]
a, b = r["pixel_W"][0]
assert a > 0 and isclose(a, b, rel_tol=1e-12)
# Same 8x4 quadrature centers specified as ordinary observation points.
grid = solve(**dict(case, shape=[4,8], target_origin_nm=[-350,-150], dx_nm=100, dy_nm=100))
assert isclose(sum(map(sum, grid["flux_z_W_m2"]))*1e-14, r["active_W"], rel_tol=1e-12)
plane["field_unit_v_m"] = 4
sensor["samples_per_axis"] = 4
s = solve(**case, detector=sensor)["detector"]
assert isclose(s["active_W"]-s["active_change_W"], 4*r["active_W"], rel_tol=1e-12)
sensor["active_nm"] = [500,200]
try:
    solve(**case, detector=sensor)
except ValueError:
    pass
else:
    raise AssertionError("overlapping active area")
