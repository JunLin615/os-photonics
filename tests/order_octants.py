"""Opposite collection at the two depths of a standing wave."""
from pathlib import Path
from runpy import run_path
import json
import math
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_mesh.py")))
archive = process.octants(case["out"])
sensor = archive["detector"]
cal = sensor["lines"][0]["calibration"]
for row in cal["R"]:
    row.update(A_per_absorbed_W=1,collection=[1,0] if row["center_nm"][2]==80 else [0,1])
for row in cal["T"]:
    row.update(A_per_absorbed_W=0)
batch = dict(positive=dict(sensor["positive"],dark_A=0),negative=dict(sensor["negative"],dark_A=0),
             calibrations=[cal])
expected = (case["watts"](80)[0]-case["watts"](60)[0])/2
def read():
    out = process.replay(archive,batches=dict(mask=batch),required=dict(difference_A=[-1e-22,1e-22]),
          holdouts_csv="batch,design,scenario,reading,observed_A,tolerance_A,kind,source\n"
                       f"mask,glass,nominal,difference_A,{expected},1e-22,analytic,weak loss\n")
    json.dumps(out,allow_nan=False)
    return out["results"]["mask"]["designs"]["glass"]["scenarios"]["nominal"]["readout"]
r = read()
change = r["mesh_change"]["full"]
print(expected,r["readings"],change)
assert math.isclose(r["readings"]["difference_A"],expected,rel_tol=1e-4)
assert change["shifts_A"]["readings"]["difference_A"]==[r["readings"]["difference_A"]]
assert r["status"]=="within_tolerance"
archive["mesh"]["tolerance_A"]=abs(expected)/2
assert read()["status"]=="unresolved"
assert len(case["out"]["detector"]["lines"][0]["calibration"]["R"])==1
