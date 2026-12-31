from math import isclose
from os_photonics.aperture_camera import solve
from os_photonics.camera_heat import convert
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
# Electrical calibration and optical heating cover different wavelengths.
del case["response"]
camera = solve(**case)
assert camera["status"] == "partial"
bands = [dict(wavelength_nm=w, absorptance=a, heat_fraction=h) for w,a,h in
         [(500,.8,.25), (600,.5,1)]]
job = dict(kind="synthetic", source="synthetic surface absorption", bands=bands)
r = convert(camera, **job)
green, red = [m["path"]["steps"][-1]["detector"]["active_W"] for m in camera["modes"]]
assert r["status"] == "covered" and isclose(r["covered_absorbed_W"], .8*green+.5*red)
assert isclose(r["heat"]["total_W"], .2*green+.5*red)
assert r["heat"]["points_m"][0][:2] == [0,0] and isclose(r["heat"]["points_m"][0][2], 2e-6)
assert isclose(r["heat"]["cell_edges_m"][0][2], -120e-9)
partial = convert(camera, **dict(job, bands=bands[:1]))
assert partial["heat"] is None and partial["missing_modes"] == ["red"]
assert isclose(partial["covered_heat"]["total_W"], .2*green)
for mode in case["modes"]:
    mode["path"]["steps"][-1]["frame"]["v"] = [0,-1,0]
back = convert(solve(**case), **job)
assert back["heat"] is None and all(p["backflow"] for p in back["excluded"])
