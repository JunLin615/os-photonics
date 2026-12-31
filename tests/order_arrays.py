"""Frozen process shortlist versus an independent split current and Fresnel transmission."""
import json
from pathlib import Path
from runpy import run_path
from os_photonics import order_process

data = run_path(str(Path(__file__).with_name("order_band.py")))
receiver = dict(axis=[0,0,1],half_angle_deg=5,
                lines=[dict(wavelength_nm=600,angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])])
power = dict(source="glass Fresnel",kind="analytic",scenario="nominal",receiver=receiver,
             observed_W=.001*.96,tolerance_W=1e-10)
report = order_process.solve(model=data["model"],designs=dict(glass=data["geometry"]),
                             scenarios=dict(nominal=[{}],etched=[dict(depth_nm=-5)]),
                             min_width_nm=10,min_depth_nm=20,
                             requirements=[dict(receiver=receiver,lower_W=.0009,upper_W=.001)],
                             holdouts=[power])
assert report["shortlist"]==["glass"]
saved = json.dumps(report,allow_nan=False)
reference = data["reference"]
p,m = reference(600,.5,2,35)+reference(610,.9,1.5,35)+[1e-20,2e-20]
holdout = dict(source="discrete TE Green function",kind="independent_numerical",
               scenario="etched",reading="difference_A",observed_A=float(p-m),tolerance_A=1e-28)
job = dict(detector=data["inputs"](),grid=data["grid"],quadrature=dict.fromkeys("RT",data["quadrature"]),
           required=dict(sum_A=[1e-18,2e-18],difference_A=[-2e-19,0]),holdouts=[holdout])
result = order_process.arrays(json.loads(saved),**job)
json.dumps(result,allow_nan=False)
print(result["accepted"],p-m)
assert result["accepted"]==["glass"]
assert "return_bank" not in job["detector"]["lines"][0]["front"]
holdout["observed_A"] = 0
second = order_process.arrays(report,**job)["designs"]["glass"]
assert second["system"]==second["optical"]=="pass" and second["status"]==second["current"]=="fail"
assert second["scenarios"]==result["designs"]["glass"]["scenarios"]
assert saved==json.dumps(report)
job["holdouts"] = []
job["detector"]["lines"][0]["wavelength_nm"] = 605
last = order_process.arrays(report,**job)["designs"]["glass"]
assert last["current"]==last["system"]==last["status"]=="unresolved"
assert last["scenarios"]["etched"]["readout"]["missing_knots_nm"]==[605]
job["detector"] = data["inputs"]()
job["errors"] = dict(source="dark box",kind="synthetic",positive_A=1e-21,negative_A=2e-21,
                     lines=[dict(wavelength_nm=w,**{k:[dict(center_nm=data["center"],A_per_absorbed_W=0)]
                                                   for k in "RT"}) for w in (600,610)])
job["holdouts"] = [dict(holdout,observed_A=float(p-m))]
bounded = order_process.arrays(report,**job)["designs"]["glass"]
assert bounded["system"]=="pass" and bounded["current"]==bounded["status"]=="unresolved"
for line in job["errors"]["lines"]:
    line["R"][0]["collection"] = [.3,.5]
    line["T"][0]["collection"] = [.2,.15]
varying = order_process.arrays(report,**job)["designs"]["glass"]
assert varying["system"]=="unresolved" and varying["optical"]=="pass"
offsets = varying["scenarios"]["etched"]["readout"]["offsets_A"]["readings"]["difference_A"]
assert offsets["joint"]==offsets["collection"] and offsets["gain"]==[0,0]
assert offsets["collection"][0]<0<offsets["collection"][1]
