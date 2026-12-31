import json
from math import isclose
import subprocess
import sys

from os_photonics.aperture_camera import solve
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
report = solve(**case)
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.aperture_camera"],
                                         input=json.dumps(case), text=True)) == report
green, red = [m["path"]["steps"][-1]["detector"]["active_W"] for m in report["modes"]]
assert report["status"] == "covered" and isclose(report["signed_active_W"], green+red)
assert isclose(report["equivalent_pixel_W"][0][0], green+red/2)
check = report["comparison"]
assert check["split_ids"]["holdout"] == ["blind"]
assert isclose(check["calibration"]["pixels"][0][0]["predicted_DN"], 10+100*(green+red/2)/8e-12)
missing = solve(**dict(case, response=None))
assert missing["missing_modes"] == ["red"] and missing["status"] == "partial"
assert missing["equivalent_pixel_W"] == [[None]] and missing["signed_active_W"] == green+red
assert missing["comparison"]["frames"][0]["chi2"] is None
def flip(mode):
    mode["path"]["steps"][-1]["frame"]["v"] = [0,-1,0]
flip(case["modes"][0])
try:
    solve(**case)
except ValueError as e:
    assert "coincide" in str(e)
else:
    raise AssertionError("mixed frames")
flip(case["modes"][1])
back = solve(**case)
assert back["status"] == "partial" and isclose(back["signed_active_W"], -green-red)
assert back["backflow"] == [dict(row=0, column=0, modes=["green","red"])]
assert back["equivalent_pixel_W"] == [[None]]
