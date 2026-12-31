"""Two contacts constrain the same unknown illumination, with uncertain split maps."""
from pathlib import Path
from runpy import run_path
from copy import deepcopy
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_masks.py")))
report = case["report"]
def split(a,b):
    m = deepcopy(case["anchors"][1])
    m["calibrations"][0]["R"][0]["collection"] = [a,b]
    return m

# (positive,negative) minus dark = (6,2) e-20. Fixed total identifies scale .4.
job = dict(source="shared monitor",kind="synthetic",anchors=[split(.5,.5)],
           alternatives=[[split(1,0)]],power_scale={"a":[.2,.8]},
           powers_csv=case["header"]+case["a"],
           currents_csv=case["readings"].replace("3e-20","7e-20"))
job["currents_csv"] = job["currents_csv"].replace(",time","").replace(",0,0\n",",0\n")
out = process.masks(report,**job)
print(out["weights"],out["systems"])
assert out["weights"]==[["1/2","1/2"]] and out["anchor_index"]==[0,0]
assert process.masks(report,**dict(job,alternatives=None))["reason"]=="inconsistent_masks"
assert process.masks(report,**dict(job,power_scale={"a":[.41,.8]}))["reason"]=="inconsistent_masks"
# With no negative response, the other channel alone constrains the scale.
job["currents_csv"]=job["currents_csv"].replace("4e-20","2e-20")
assert process.masks(report,**job)["weights"]==[["0","1"]]
job.update(drift=dict(at=.5,max_change=[0]),currents_csv=job["currents_csv"].replace("_error\n","_error,time\n").rstrip()+",0\n")
assert sorted(process.masks(report,**job)["weights"])==[["0","1"],["1/2","1/2"]]
