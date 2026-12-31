"""Set-valued drift updates with no feedback to the blind acquisition plan."""
from os_photonics.process_lots import solve
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
study.update(calibration_ranges=True,forecast_steps=12,count_budget=1,
    count_options=[dict(id="later",instrument="M",time_s=10,lot="C",row="witness",cost=1,error_counts=1)],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[500,1500],
        dark_counts=[-20,100],drift_counts_s=[-4,4],quadratic_counts_s2=[.25,.25])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",text=header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
a,M,0,A,witness,,280,200
b,M,1,B,witness,,280,200
""")
blind = solve(**study,plan_only=True)
assert blind["count_plan"]["selected"]==["later"]
study["protocol_sha256"] = blind["protocol_sha256"]
raw["holdout"] = dict(source="test",text=header+"c,M,5,C,witness,,401.25,2\n")
raw["followup"] = dict(kind="synthetic",source="test",
    text="acquisition,option,instrument,time_s,lot,row,counts,error_counts\nd,later,M,10,C,witness,435,1\n")
out = solve(**study)
assert out["count_plan"]==blind["count_plan"] and out["retained"]==["1.6","2"]
assert out["status"]=="feasible" and "outer_calibration" not in out["models"][0]["shared_joint"]
model = out["models"][1]
assert model["shared_training"]==blind["models"][1]["shared_training"]
# Quarter-wave air/2/air R=.36. Counts = 380 + r t + .25 t².
for name,a,b in [("shared_training",-4,4),("shared_before_followup",2.6,3.4),("shared_joint",2.9,3.1)]:
    m, = model[name]["outer_calibration"]
    print(name,m)
    assert m["gain_counts"]==[1000]*2 and m["dark_counts"]==[20]*2 and m["quadratic_counts_s2"]==[.25]*2
    lo,hi = m["drift_counts_s"]
    assert 0<=a-lo<1e-6 and 0<=hi-b<1e-6
raw["followup"]["text"] = raw["followup"]["text"].replace("435","500")
bad = solve(**study)
assert bad["status"]=="excluded" and bad["count_plan"]==out["count_plan"]
assert bad["models"][1]["shared_before_followup"]==model["shared_before_followup"]
