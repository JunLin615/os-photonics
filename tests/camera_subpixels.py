"""Compare saved subpixel heat with an independently segmented tilted detector."""
from math import isclose
from os_photonics.aperture_camera import solve
from os_photonics.aperture_path import solve as propagate
from os_photonics.camera_heat import convert
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
job = dict(source="synthetic", kind="synthetic", subpixels=True,
           bands=[dict(wavelength_nm=w, absorptance=a, heat_fraction=h)
                  for w,a,h in [(500,.8,.25), (600,.5,1)]])

for mode in case["modes"]:
    mode["path"]["steps"][-1]["detector"].update(save_subpixels=True, pitch_nm=[300,300],
                                                active_nm=[200,160])
camera = solve(**case)
report = convert(camera, **job)
coarse = convert(camera, **dict(job, subpixels=False))
heat = report["heat"]
assert report["footprint_shape"] == [1,1,4,4]
assert isclose(heat["total_W"], coarse["heat"]["total_W"])
assert isclose(report["covered_absorbed_W"], coarse["covered_absorbed_W"])
assert isclose(heat["cell_edges_m"][0][2], -30e-9)
assert max(heat["power_W"]) > min(heat["power_W"]) > 0
expected = [0.]*16
for mode, factor in zip(case["modes"], (.2,.5)):
    step = mode["path"]["steps"][-1]
    step["detector"] = dict(shape=[4,4], center_nm=[0,0], pitch_nm=[50,40], samples_per_axis=1)
    d = propagate(**mode["path"])["steps"][-1]["detector"]
    for k in range(16):
        j,i = divmod(k,4)
        expected[k] += factor*(d["pixel_W"][j][i]-d["pixel_change_W"][j][i])
        x,y,z = heat["points_m"][k]
        assert isclose(x, (i-1.5)*40e-9) and isclose(y, (j-1.5)*40e-9)
        assert isclose(z, 2e-6-(i-1.5)*30e-9)
assert all(isclose(a,b) for a,b in zip(expected, heat["power_W"]))

d = camera["modes"][0]["path"]["steps"][-1]["detector"]
d["subpixel_W"][0][0][1][2] = -1e-15
partial = convert(camera, **job)
assert partial["heat"] is None and partial["excluded"][0]["subcolumn"] == 2
del d["subpixel_W"]
try:
    convert(camera, **job)
except ValueError:
    pass
else:
    raise AssertionError("lost fine quadrature")
