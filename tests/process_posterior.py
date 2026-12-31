"""Set-valued drift updates with no feedback to the blind acquisition plan."""
import json
import subprocess
import sys
from os_photonics import process_table,process_film
from os_photonics.process_lots import solve,posterior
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
sample = dict(wavelength_nm=600,angle_deg=0)
system = dict(id="fresh",source="synthetic",resolution_nm=.25,layer_radius_nm=[0],
    export_table=True,export_process_boxes=True,stacks=study["job"]["stacks"],
    rows=[dict(id="T",device="coating",quantity="T",limits_W=[.000639,.000641],
               samples=[dict(sample,polarization="s",power_W=.001)])])
study["systems"] = [system]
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
# Blind system still covers both materials. Independent n=2 Airy T=.64.
assert out["acceptance"]=={"fresh":"unresolved"}
post = posterior(out)
assert post["acceptance"]=={"fresh":"pass"} and list(post["conditioning"]["retained"])==["2"]
request = dict(table=post["systems"][0]["table"],rows=system["rows"])
readout = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                    text=True,input=json.dumps(request)))
assert readout["conditioning"]==post["conditioning"]
lo,hi = readout["channels"][0]["predicted_W"]
assert lo<=.00064<=hi and hi-lo<1e-9 and readout["acceptance"]=="pass"
bundle = process_film.bind(study=study,system_id="fresh",conditioning="joint",max_samples=1,
                           films=[dict(device="coating",samples=[sample])])
assert len(bundle["data"]["cells"])==1 and bundle["data"]["cells"][0]["model"]=="2"
cells = process_table.replay(bundle=bundle,rows=system["rows"])
assert cells["conditioning"]==post["conditioning"] and cells["acceptance"]=="pass"
assert len(out["systems"][0]["table"]["data"]["models"])==2
for stage in ("joint","before_followup"):
    film = dict(device="coating",samples=[sample],heat_basis=True)
    thermal = process_film.bind(study=study,system_id="fresh",conditioning=stage,
                                enclose=True,films=[film],max_samples=9)
    illumination = dict(device="coating",sample_index=0,
                        launch=dict(power_W=.001,jones=[[1,0],[0,0]]))
    heat = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                      text=True,input=json.dumps(dict(bundle=thermal,illuminations=[illumination]))))
    assert heat["conditioning"]==posterior(out,stage=stage)["conditioning"]
    single, = heat["cells"]
    assert single["model"]=="2" and single["loads"]["coating"]["layer_ranges_W"]==[[0,0]]
raw["followup"]["text"] = raw["followup"]["text"].replace("435","500")
bad = solve(**study)
assert bad["status"]=="excluded" and bad["count_plan"]==out["count_plan"]
assert bad["models"][1]["shared_before_followup"]==model["shared_before_followup"]
assert posterior(out,stage="before_followup")==posterior(bad,stage="before_followup")
assert posterior(bad)["acceptance"]=={"fresh":"unresolved"}
assert posterior(bad)["systems"][0]["channels"][0]["predicted_W"] is None
try:
    posterior(blind)
except ValueError:
    pass
else:
    raise AssertionError("conditioned an open study")
