"""Compare prescribed aperture traces under a rigid rotation of the bench."""
from math import isclose
from pathlib import Path
import runpy
from os_photonics.fiber_trace import solve
from os_photonics.fiber_lines import solve as lines

request = runpy.run_path(str(Path(__file__).resolve().parents[1]/"examples"/"aperture_fiber.py"))["request"]
case = request(450)
job = case["left"]["aperture"]
job.update(shape=[11,11], dx_nm=600, dy_nm=600, subcells=4)
flat = solve(**case)
# Rotate x,y,z onto bench y,z,x. Offset the entire setup.
frame = dict(origin_nm=[7,11,13], u=[0,1,0], v=[0,0,1])
end = dict(frame, origin_nm=[2507,-2989,-2987])
path = dict(source=job["source"], plane=job["plane"], frame=frame, steps=[
    dict(frame=end, shape=job["shape"], dx_nm=600, dy_nm=600, subcells=4)])
case["left"] = dict(aperture_path=path, axis_nm=[3450,3000])
rotated = solve(**case)
assert rotated["line"] == flat["line"]
assert rotated["aperture"]["fiber_frame"]["origin_nm"] == [2507,461,13]
assert rotated["aperture"]["fiber_frame"]["normal"] == [1,0,0]

# A genuinely oblique target. Check signed tangential flux and the retained bench frame.
end.update(u=[-.6,.8,0], origin_nm=[4307,-2389,-2987])
case["left"]["axis_nm"] = [3000,3000]
tilt = solve(**case)
assert tilt["aperture"]["fiber_frame"]["origin_nm"] == [2507,11,13]
assert tilt["aperture"]["fiber_frame"]["normal"] == [.8,.6,0]
flux = sum(map(sum, tilt["aperture"]["steps"][-1]["flux_z_W_m2"]))*600**2*1e-18
assert isclose(flux, tilt["projections"]["left"]["input_net_W"], rel_tol=1e-12)
assert tilt["line"] != rotated["line"]
arguments = {key: case[key] for key in ("source", "parameters", "start_nm", "reference_ohm")}
result = lines(**arguments, lines=[dict(frequency_Hz=f, left=case["left"], right="dark")
                                   for f in ["135e12","193e12"]])
assert result["status"] == "partial" and result["lines"][1]["line"] == tilt["line"]
shift = dict(case["left"], axis_nm=[3200,3000])
try:
    lines(**arguments, lines=[dict(frequency_Hz="193e12", left=case["left"], right="dark"),
                              dict(frequency_Hz="194e12", left=shift, right="dark")])
except ValueError as e:
    assert "same registered" in str(e)
else:
    raise AssertionError("summed different fiber placements")
