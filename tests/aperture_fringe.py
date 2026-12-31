from math import isclose
import subprocess
import sys
import json

from os_photonics.aperture_fringe import read, solve
from os_photonics.aperture_path import solve as direct
from os_photonics.utilities import guide

case = guide("aperture_fringe")["example"]
out = solve(**case)
assert json.loads(subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.aperture_fringe"],
                                         input=json.dumps(case), text=True)) == out
table = json.loads(json.dumps(out["response"]))
one = table["individual_W"][0][0][0]
for phase, scale in [([0,0],2), ([1,0],2), ([0,.5],1), ([0,-1],4), ([0,1],0)]:
    assert isclose(read(table, phase)["active_W"], scale*one, abs_tol=1e-31)

# Independent direct propagation of the summed vector source.
a, b = case["paths"]
b["steps"][0].pop("mask")
b["plane"].update(ex=[[[0,-1]]], ey=[[[.3,-.5]]])
for p in [a,b]:
    p["steps"][1]["frame"].update(v=[0,.8,.6])
    p["steps"][1]["detector"].update(shape=[1,2])
table = solve(**case)["response"]
combined = dict(a, plane=dict(a["plane"], ex=[[[1.8,-.6]]],ey=[[[.58,.94]]]))
expected = direct(**combined)["steps"][-1]["detector"]["pixel_W"][0]
for value, target in zip(read(table, [.6,.8])["pixel_W"][0], expected):
    assert isclose(value, target, rel_tol=1e-12)
b["plane"]["wavelength_nm"] = 600
try:
    solve(**case)
except ValueError as e:
    assert "wavelength" in str(e)
else:
    raise AssertionError("mixed wavelengths")
