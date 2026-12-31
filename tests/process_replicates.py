"""Joint replicate acquisitions constrain the same fraction without averaging."""
from os_photonics import process_lots
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
study["shared_instruments"] = [
    dict(id="M",source="synthetic",gain_counts=[900,1100],dark_counts=[0,100],
         drift_counts_s=[-10,10],quadratic_counts_s2=[-1,1]),
    dict(id="N",source="synthetic",gain_counts=[1800,2200],dark_counts=[0,50],
         drift_counts_s=[0,0])]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
train = header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
black,N,0,,,0,10,0
white,N,0,,,1,2010,0
a,M,-10,A,witness,,375,1
a2,M,0,A,witness,,380,1
a3,M,10,A,witness,,435,1
b,M,10,B,witness,,435,1
"""
held = header+"""c,M,20,C,witness,,540,1
c2,N,30,C,witness,,730,1
"""
raw = dict(source="synthetic fit",text=train,replicates="joint",
           holdout=dict(source="synthetic held",text=held))
study["raw_csv"] = raw
out = process_lots.solve(**study)
print(out["raw_csv"]["extra_readings"])
assert out["status"]=="feasible" and out["retained"]==["2"]
assert [r["count"] for r in out["raw_csv"]["extra_readings"]]==[2,1]
raw["holdout"]["text"] = held.replace("730","750")
bad = process_lots.solve(**study)
assert bad["status"]=="excluded"
assert bad["models"][1]["shared_training"]==out["models"][1]["shared_training"]
# Even for a broad optical cell the same fraction cannot give both readings
# at the same time and on the same meter.
study["job"].update(layer_radius_nm=[5],resolution_nm=10)
raw["holdout"]["text"] = held+"c3,M,20,C,witness,,543,1\n"
assert process_lots.solve(**study)["status"]=="excluded"
