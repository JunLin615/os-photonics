import json
import subprocess
import sys
import tempfile
from pathlib import Path
from os_photonics import archive, solve
from os_photonics.field_csv import solve as resume
from os_photonics.utilities import guide

case = guide("field_csv")["example"]
r = resume(**case)
assert r["output_z_nm"] == 775 and abs(complex(*r["output"]["ex"][0][0])+2) < 1e-13
for bad in [case["text"]*2, case["text"].replace("ey", "ex"),
            case["text"].replace("650,ey", "651,ey"), case["text"].replace("500,0,", "500,7,")]:
    try:
        resume(**dict(case, text=bad))
    except ValueError:
        continue
    raise AssertionError(bad)

with tempfile.TemporaryDirectory() as tmp:
    name = Path(tmp)/"case.zip"
    req = dict(r["request"], field_unit_v_m=3, ex=[[[1,0],[0,2],[1,1]]],
               ey=[[[0,1],[0,0],[1,0]]], steps=[dict(gap_nm=100, save=True), dict(gap_nm=125)])
    archive.write(name, [dict(id="beam", request=req)], source="synthetic")
    script = Path(__file__).resolve().parents[1]/"examples"/"read_field.py"
    text = subprocess.check_output([sys.executable, "-I", "-S", str(script), str(name),
                                    "beam", "--step", "0"], text=True)
    out = resume(**dict(case, text=text, shape=[1,3], phase="exp(-iwt)"))
    assert out["supplied_ez_ignored"] and out["output_z_nm"] == 225
    direct = solve(req)["result"]
    for key in ("ex", "ey", "ez"):
        for a, b in zip(out["output"][key][0], direct[key][0]):
            assert abs(complex(*a)-3*complex(*b)) < 1e-12

    name = Path(tmp)/"lines.zip"
    request = dict(utility="screen_power", arguments=guide("screen_power")["example"])
    archive.write(name, [dict(id="lines", request=request)], source="synthetic")
    text = subprocess.check_output([sys.executable, "-I", "-S", str(script), str(name),
                                    "lines", "--mode", "red", "--step", "0"], text=True)
    out = resume(**dict(case, text=text, phase="exp(-iwt)"))
    assert out["request"]["wavelength_nm"] == 600
    assert abs(out["output"]["diagnostics"]["incident"]["forward_W"]-.002) < 1e-15
