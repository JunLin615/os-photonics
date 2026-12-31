"""Preserve profile and calibration projections on joint deposition cells."""
from math import pi,sin
from os_photonics.process_lots import solve, posterior
from os_photonics.utilities import guide

def airy(d,w):
    x = (.75*sin(4*pi*d/w))**2
    return x/(1+x)

study = guide("process_lots")["example"]
study["models"] = study["models"][1:]
study["job"]["resolution_nm"] = 5
study["job"]["stacks"][0]["method"] = "taylor"
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
row = study["job"]["rows"][0]
row.update(profile="r",samples=[dict(weight=1,polarization="s",angle_deg=0)])

def scan(w):
    return dict(kind="synthetic",source="synthetic scan",
                text=f"profile,wavelength_nm,weight,relative_response\nr,{w},1,\n")


def count(d,t):
    return 1000*(.4*airy(d,400)+.6*airy(d,600))+2*t


study.update(calibration_ranges=True,process_regions=True,max_groups=7,
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[1000]*2,
        dark_counts=[0,0],drift_counts_s=[-10,10])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",profile_mix=dict(a=scan(400),b=scan(600)),
    text=header+f"open,M,0,,,1,1000,0\nar,M,0,A,witness,,{count(72,0)},2\n")
blind = solve(**study,plan_only=True)
raw["holdout"] = dict(source="held",text=header+f"cr,M,4,C,witness,,{count(78,4)},2\n")
out = solve(**study,protocol_sha256=blind["protocol_sha256"])
assert out["models"][0]["shared_training"]==blind["models"][0]["shared_training"]
joint = out["models"][0]["shared_joint"]
assert not joint["budget"] and joint["visited"]==7
record, = posterior(out)["process_regions"]
assert record["regions"]==joint["regions"]
assert len(record["regions"])==4
for region in record["regions"]:
    lots = region["lots"]
    band = region["outer_profile_weights"]["a"]
    rate = region["outer_calibration"][0]["drift_counts_s"]
    print([l["boxes"] for l in lots.values()],band,rate)
    assert not region["coarse"]
    if lots["A"]["boxes"][0][1]==[0,5] and lots["C"]["boxes"][0][1]==[-5,0]:
        assert band[1]<.38 and rate[1]<0
    if lots["A"]["boxes"][0][1]==[-5,0] and lots["C"]["boxes"][0][1]==[0,5]:
        assert band[0]<=.4<=band[1] and rate[0]<=2<=rate[1]
        lo,hi = lots["C"]["fractions"]["system"]
        assert lo<=1-airy(78,600)<=hi
study["max_groups"] = 1
coarse = solve(**study)["models"][0]["shared_joint"]
assert coarse["budget"] and coarse["visited"]==1
region, = coarse["regions"]
assert region["coarse"] and all(len(lot["boxes"])==2 for lot in region["lots"].values())
assert region["outer_calibration"]==joint["outer_calibration"]
