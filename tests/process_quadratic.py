"""Quadratic dark transfer with separately sourced holdout acquisitions."""
from copy import deepcopy
from hashlib import sha256
from os_photonics import process_lots
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
meter = dict(id="M",source="synthetic",gain_counts=[900,1100],dark_counts=[0,100],
             drift_counts_s=[-10,10],quadratic_counts_s2=[-1,1])
study["shared_instruments"] = [meter]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\r\n"
train = header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
early,M,-10,,,0,15,0
late,M,10,,,0,75,0
a,M,0,A,witness,,380,1
b,M,10,B,witness,,435,1
"""
held = header+"c,M,20,C,witness,,540,1\r\n"
raw = dict(source="synthetic fit",text=train,holdout=dict(source="synthetic held",text=held))
study["raw_csv"] = raw
frozen = deepcopy(study)
out = process_lots.solve(**study)
assert study==frozen and out["retained"]==["2"] and out["status"]=="feasible"
assert out["raw_csv"]["holdout"]["sha256"]==sha256(held.encode()).hexdigest()
model = out["models"][1]
m, = model["shared_training"]["witness"]["calibration"]
assert m==dict(id="M",gain_counts=1000,dark_counts=20,drift_counts_s=3,quadratic_counts_s2=.25)
print(m)
raw["holdout"]["text"] = held.replace("540","550")
bad = process_lots.solve(**study)
assert bad["status"]=="excluded" and bad["retained"]==out["retained"]
assert bad["models"][1]["shared_training"]==model["shared_training"]
assert bad["models"][1]["holdouts"]==model["holdouts"]
for wrong in (held.replace("c,M","a,M"),held+"ref,M,5,,,0,20,1",held.replace(",C,",",A,")):
    raw["holdout"]["text"] = wrong
    try:
        process_lots.solve(**study)
    except ValueError:
        pass
    else:
        raise AssertionError(wrong)
raw["holdout"]["text"] = held
del meter["quadratic_counts_s2"]
assert process_lots.solve(**study)["status"]=="no_training_model"
