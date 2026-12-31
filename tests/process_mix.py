"""Synthetic profile mixtures, an independent Airy/HiGHS check and blind acquisition."""
from copy import deepcopy
from math import pi,sin
from scipy.optimize import linprog
from os_photonics.process_lots import solve, posterior
from os_photonics.utilities import guide
from os_photonics.process_files import _estimate

def airy(w):
    v = (.75*sin(300*pi/w))**2
    return v/(1+v)


def scan(red,blue):
    return dict(kind="synthetic",source="synthetic scan",
                text=f"profile,wavelength_nm,weight,relative_response\nr,{red},3,\nb,{blue},2,\n")


study = guide("process_lots")["example"]
study["models"] = study["models"][1:]
study["job"]["layer_radius_nm"] = [0]
for lot in study["lots"]:
    del lot["readings"]
row = study["job"]["rows"][0]
row.update(profile="r",samples=[dict(weight=1,polarization="s",angle_deg=0)])
study["job"]["rows"].append(dict(row,id="second",profile="b"))
study.update(calibration_ranges=True,lp_limits=dict(max_cells=1000),forecast_steps=18,
    forecast_counts=[dict(instrument="M",time_s=10,lot="C",row="second")],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[500,1500],
        dark_counts=[-20,100],drift_counts_s=[-10,10])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",profile_mix=dict(a=scan(600,300),b=scan(300,600)),
    text=header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
ar,M,2,A,witness,,152,3
ab,M,3,A,second,,263,4
br,M,4,B,witness,,158,4
bb,M,6,B,second,,272,4
""")
assert _estimate(study)["lots"]==2*3*3*2*1023
discrete = deepcopy(study)
discrete["raw_csv"]["profile_set"] = discrete["raw_csv"].pop("profile_mix")
assert solve(**discrete,plan_only=True)["retained"]==[]
blind = solve(**study,plan_only=True)
model, = blind["models"]
training = model["shared_training"]
assert training["status"]=="feasible"
# Independent variables are weight of scan a and dark drift in counts/s.
A,B = [],[]
for red,t,c,e in [(1,2,152,3),(0,3,263,4),(1,4,158,4),(0,6,272,4)]:
    x,y = (airy(600),airy(300)) if red else (airy(300),airy(600))
    for sign in (-1,1):
        A.append([sign*1000*(x-y),sign*t])
        B.append(sign*(c-20-1000*y)+e)
for coeff,offset,lohi,tol in [
    ([1,0],0,training["outer_profile_weights"]["a"],1e-6),
    ([0,1],0,training["outer_calibration"][0]["drift_counts_s"],1e-6),
    ([-360,10],380,model["blind_counts"][0]["counts"],.005)]:
    for sign,edge in zip((1,-1),lohi):
        truth = linprog([sign*v for v in coeff],A,B,bounds=[(0,1),(-10,10)]).fun*sign+offset
        assert -1e-10<=sign*(truth-edge)<tol,(edge,truth)
    print(lohi)
study["protocol_sha256"] = blind["protocol_sha256"]
raw["holdout"] = dict(source="synthetic",text=header+"cr,M,10,C,witness,,176,1\ncb,M,10,C,second,,284,1\n")
out = solve(**study)
assert out["status"]=="feasible"
assert set(posterior(out)["conditioning"]["profile_mix_sha256"])=={"a","b"}
joint = out["models"][0]["shared_joint"]
assert joint["outer_profile_weights"]["a"][0]>.347
assert joint["outer_profile_weights"]["a"][1]<.353
assert abs(sum(joint["witness"]["profile_weights"].values())-1)<1e-12
raw["holdout"]["text"] = raw["holdout"]["text"].replace("284","176")
bad = solve(**study)
assert bad["status"]=="excluded" and bad["models"][0]["blind_counts"]==model["blind_counts"]
