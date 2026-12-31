"""A single continuous latent coordinate persists across drifting standards."""
from pathlib import Path
from runpy import run_path
from copy import deepcopy
from fractions import Fraction
from os_photonics import order_process as process

sample = run_path(str(Path(__file__).with_name("order_standards.py")))
case,report = sample["case"],sample["report"]
job = dict(sample["job"],fixed_steps=4)
job["currents_csv"]=job["currents_csv"].replace("2e-20","4e-20")
out = process.masks(report,**job)
print(out["parameter_cover"],out["witness"])
assert out["witness"]["parameter"]=="1/2"
assert out["parameter_cover"]==[["1/4","1/2"],["1/2","3/4"]]
assert out["bounds"]=="outer"
assert process.masks(report,**dict(job,max_systems=3))["reason"]=="system_budget"
job["powers_csv"]+=case["b"]
job["power_scale"]["b"]=[.2,.8]
job["currents_csv"]+="b,4e-20,0,5e-20,0,1\n"
# Equal final split means beta=0, incompatible with initial beta=.5.
assert process.masks(report,**dict(job,fixed_steps=None))["status"]=="computed"
assert process.masks(report,**job)["reason"]=="inconsistent_masks"
assert process.masks(report,**dict(job,fixed_steps=1))["reason"]=="no_verified_trajectory"

# Two families with independent drifting weights, second has unknown gain
# 1-beta/2. End signal needs effective weight .6 so beta <= .8.
low = deepcopy(case["anchors"][1])
low["calibrations"][0]["R"][0]["A_per_absorbed_W"]=.5
job = dict(case["job"],alternatives=[[],[low]],fixed_steps=8,drift=dict(at=.75,max_change=[1,1]))
out = process.masks(report,**job)
print(out["parameter_cover"],out["witness"],out["systems"])
assert out["parameter_cover"][-1]==["3/4","7/8"]
w = list(map(Fraction,out["witness"]["weights"]))
assert w[1]+w[2]/2==Fraction(1,5) and w[4]+w[5]/2==Fraction(3,5)
assert w[2]*w[4]==w[1]*w[5]
assert process.masks(report,**dict(job,max_systems=out["systems"]-1))["reason"]=="system_budget"
replay = process.replay(report,**dict(case["request"],batches={"lot":out["batch"]},
                                      required=dict(sum_A=[0,2e-18])))
assert replay["results"]["lot"]["accepted"]==["glass"]
