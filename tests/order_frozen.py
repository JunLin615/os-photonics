"""Distinguish true temporal drift from an unknown fixed anchor realization."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process

sample = run_path(str(Path(__file__).with_name("order_standards.py")))
case,report = sample["case"],sample["report"]
job = dict(sample["job"],fixed_choices={"equal":[0],"positive":[1]})
out = process.masks(report,**job)
assert out["choice"]==["positive"] and out["excluded"]==["equal"]
assert out["trajectories"]==[dict(start=["1"],end=["1"])]
assert out["systems"]==2
short = process.masks(report,**dict(job,max_systems=1))
assert short["reason"]=="system_budget" and "batch" not in short
# Initial signal (6,0), final (3,3) at scale .3 and identical nominal watts.
job["powers_csv"]+=case["b"]
job["power_scale"]["b"]=[.2,.8]
job["currents_csv"]+="b,4e-20,0,5e-20,0,1\n"
assert process.masks(report,**dict(job,fixed_choices=None))["weights"]==[["1/2","1/2"]]
bad = process.masks(report,**job)
assert bad["excluded"]==["equal","positive"] and "batch" not in bad
# A fixed factor of two in gain changes the weights required at both times.
from copy import deepcopy
low = deepcopy(case["anchors"][1])
low["calibrations"][0]["R"][0]["A_per_absorbed_W"]=.5
job = dict(case["job"],alternatives=[[],[low]],fixed_choices={"full":[0,0],"half":[0,1]},
           drift=dict(at=.75,max_change=[1,1]))
out = process.masks(report,**job)
print(out["trajectories"],out["choice"],out["excluded"])
assert out["excluded"]==["half"] and out["choice"]==["full"]
assert out["weights"]==[["1/2","1/2"]]
replay = process.replay(report,**dict(case["request"],batches={"lot":out["batch"]},
                                      required=dict(sum_A=[0,2e-18])))
assert replay["results"]["lot"]["accepted"]==["glass"]
