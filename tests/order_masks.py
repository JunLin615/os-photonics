"""Recover a parallelogram of feasible joint maps from two mixed illuminations."""
from pathlib import Path
from runpy import run_path
from copy import deepcopy
import json
import numpy as np
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_disk.py")))
report = case["out"]
sensor = report["detector"]
base = dict(positive=sensor["positive"],negative=sensor["negative"],
            calibrations=[line["calibration"] for line in sensor["lines"]])
anchors = []
# Anchor zero loses all carriers. Others split R or T equally.
for i in range(3):
    anchor = deepcopy(base)
    for j,side in enumerate("RT",1):
        row = anchor["calibrations"][0][side][0]
        row.update(A_per_absorbed_W=1,collection=[.5,.5] if i==j else [0,0])
    anchors.append(anchor)
powers = """exposure,wavelength_nm,side,x_nm,y_nm,distance_nm,absorbed_W
a,600,R,0,0,70,2e-19
a,600,T,0,0,70,2e-19
b,600,R,0,0,70,4e-19
b,600,T,0,0,70,2e-19
"""
currents = """exposure,positive_A,positive_A_error,negative_A,negative_A_error
a,6e-20,1e-20,7e-20,1e-20
b,8e-20,1e-20,9e-20,1e-20
"""
job = dict(kind="synthetic",source="split masks",anchors=anchors,powers_csv=powers,currents_csv=currents)
out = process.masks(report,**job)
json.dumps(out,allow_nan=False)
# In units of 1e-19 A, .4<=x+y<=.6 and .6<=2x+y<=.8.
assert out["systems"]==55
assert out["weights"]==[["2/5","0","3/5"],["2/5","1/5","2/5"],
                        ["3/5","1/5","1/5"],["3/5","2/5","0"]]
csv = ("batch,design,scenario,reading,observed_A,tolerance_A,kind,source\n"
       "lot,glass,nominal,difference_A,-1e-20,1e-32,analytic,equal split\n")
request = dict(batches=dict(lot=out["batch"]),holdouts_csv=csv,required=dict(sum_A=[0,2e-18]))
lot = process.replay(report,**request)["results"]["lot"]
assert lot["accepted"]==["glass"]
readout = lot["designs"]["glass"]["scenarios"]["nominal"]["readout"]
r,t = case["front"],case["rear"]
predictions = [x*r+y*t+3e-20 for x,y in [(0,.6),(.2,.4),(.2,.2),(.4,0)]]
bounds = readout["bounds"]["readings"]
print(out["weights"],bounds)
np.testing.assert_allclose(bounds["sum_A"],[min(predictions),max(predictions)],atol=0,rtol=1e-10)
assert len(readout["shifts_A"]["radial"]["readings"]["sum_A"])==4
for options,reason in [(dict(max_systems=54),"system_budget"),
                       (dict(currents_csv=currents.replace("6e-20","3e-20")),"inconsistent_masks")]:
    bad = process.masks(report,**dict(job,**options))
    assert bad["reason"]==reason and "batch" not in bad
