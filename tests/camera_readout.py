from math import isclose
from os_photonics.camera_readout import solve, extract
from os_photonics.utilities import guide

case = guide("camera_readout")["example"]
out = solve(**case)
assert out["acceptance"]["status"]=="pass"
assert isclose(out["comparison"]["calibration"]["pixels"][0][0]["predicted_DN"],80)
assert solve(**dict(case,response=None))["acceptance"]["status"]=="unresolved"
case["modes"][0]["signed_W"][1] = -1e-15
out = solve(**case)
assert out["acceptance"]["status"]=="unresolved" and out["backflow"][0]["modes"]==["green"]
case["modes"][0]["signed_W"].pop()
for run in (lambda:solve(**case),lambda:extract(dict(history=[],status="unresolved"),source="cold")):
    try:
        run()
    except ValueError:
        pass
    else:
        raise AssertionError("unresolved input accepted")
