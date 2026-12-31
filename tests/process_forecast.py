"""Independent count bounds from training, with quadratic drift and a second meter."""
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
study["forecast_counts"] = [dict(instrument=m,time_s=t,lot="C",row="witness")
                            for m,t in [("M",20),("N",-15),("M",-20)]]
def run():
    out = process_lots.solve(**study)
    return out["status"],out["models"][1]["blind_counts"]
status,predictions = run()
print(predictions)
assert status=="feasible"
# The three dark values inferred from repeated A have errors ±1 count
# at ±10 and exactly zero at 0. Extrapolation weights are 1 and 3.
for row,expected in zip(predictions,[(536,544),(730,730),(416,424)]):
    lo,hi = row["counts"]
    assert row["bracket_width_counts"]<1e-5
    assert abs(lo-expected[0])<1e-5 and abs(hi-expected[1])<1e-5
raw["holdout"]["text"] = held.replace("540","600").replace("730","900")
assert run()==("excluded",predictions)
study["forecast_steps"] = 5
for coarse,fine in zip(run()[1],predictions):
    a,b = coarse["counts"]
    c,d = fine["counts"]
    assert a<=c<=d<=b

raw["holdout"]["text"] = held
study["forecast_steps"] = 32
M,N = study["shared_instruments"]
M["valid_s"],N["valid_s"] = [-10,20],[-15,30]
status,windows = run()
assert status=="feasible" and windows[:2]==predictions[:2]
assert windows[-1]["counts"] is None and windows[-1]["reason"]=="outside_valid_s"
assert process_lots.solve(**study)["meter_domains"][1]["valid_s"]==[-15,30]
for obj,key,change in [(N,"valid_s",[-15,29]),(M,"valid_s",[-9,20]),
                       (raw,"text",train.replace("a2,M,0","a2,M,21")),
                       (raw,"text",train.replace("zero,M,0","zero,M,-11")),
                       (M,"valid_s",[5,3])]:
    previous,obj[key] = obj[key],change
    try:
        run()
    except ValueError:
        pass
    else:
        raise AssertionError(change)
    obj[key] = previous
