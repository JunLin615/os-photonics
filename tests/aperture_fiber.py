"""Translation, absolute flux, symmetry and propagation of a synthetic trace."""
from math import exp, isclose
from pathlib import Path
import runpy
from os_photonics.fiber_trace import solve

request = runpy.run_path(str(Path(__file__).resolve().parents[1]/"examples"/"aperture_fiber.py"))["request"]
args = request()
result = solve(**args)
p = result["projections"]["left"]
power = result["receiver"]["output_power"]
assert power[4] > 0 and max(power[5:]) < 1e-20*power[4]
assert isclose(sum(power), p["forward_W"]*exp(-.001), rel_tol=1e-12)
shifted = request(450)
shifted["left"]["aperture"].update(origin_nm=[450,0], target_origin_nm=[-2550,-3000])
moved = solve(**shifted)["line"]["incident"]
assert max(abs(complex(*a)-complex(*b)) for a,b in zip(moved,result["line"]["incident"])) < 1e-16
# Exact integer-nm midpoint offsets remove the 1/6-pixel rounding difference (#1990).
for case in [args, shifted]:
    case["left"]["aperture"]["subcells"] = 8
assert solve(**shifted)["line"] == solve(**args)["line"]
try:
    solve(**dict(args, start_nm=2400))
except ValueError as exc:
    assert "coincide" in str(exc)
else:
    raise AssertionError("inconsistent planes")
