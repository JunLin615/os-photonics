"""Timed mixture and repeat windows jointly filter a hot part without revising the blind plan."""
import json
from cmath import exp
from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import process_files,process_feedback,process_lots,process_film,archive
from os_photonics.utilities import guide


def airy(d,w,rise=0):
    n = 2+.04j+.001*rise
    q = exp(2j*pi*n*d/w)
    a = (1-n)/(1+n)
    return abs(a*(1-q*q)/(1-a*a*q*q))**2,abs((1-a*a)*q/(1-a*a*q*q))**2


def scan(ref,w):
    return dict(kind="synthetic",source="synthetic",text=
        f"profile,wavelength_nm,weight,relative_response\nr,{ref},1,\np,{w},1,\n")


study = guide("process_lots")["example"]
study["models"] = [dict(id="lossy",source="synthetic",indices={"H":[2,.04]})]
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
job = study["job"]
job.update(layer_radius_nm=[2],resolution_nm=1)
job["stacks"][0]["method"] = "taylor"
job["stacks"].append(dict(id="ref",axes=[None],stack=dict(substrate_n=1,
    layers=[dict(n=2,thickness_nm=75,bounds_nm=[75,75])])))
row = job["rows"][0]
row.update(profile="p",samples=[dict(weight=1,polarization="s",angle_deg=0)])
job["rows"].append(dict(row,profile="r",id="anchor",device="ref"))
sample = dict(wavelength_nm=400,angle_deg=0)
study.update(process_regions=True,max_product_splits=1,calibration_ranges=True,systems=[dict(id="part",same_lot="C",
    source="synthetic",export_table=True,export_process_boxes=True,stacks=job["stacks"],
    resolution_nm=1,layer_radius_nm=[2],rows=[dict(id="T",device="coating",quantity="T",
        limits_W=[0,.001],samples=[dict(sample,polarization="s",power_W=.001)])])],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[1000,1000],
                             dark_counts=[0,0],drift_counts_s=[0,0])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",profile_mix=dict(a=scan(600,400),b=scan(300,420)),
    profile_times_s=[0,10],text=header+"open,M,0,,,1,1000,0\na,M,0,A,anchor,,72,.01\nb,M,0,A,witness,,200,200\n")
held = dict(source="synthetic",text=header+"c,M,10,C,anchor,,288,.01\nd,M,0,C,witness,,200,200\n")
# Anchor weights .2 -> .8. At t=5 the expected power is the mean.
R = 500*(airy(76.5,400)[0]+airy(76.5,420)[0])
query = dict(instrument="M",lot="C",row="witness",time_s=5)
check = dict(source="synthetic",kind="synthetic",queries=[query],windows=[[R-6,R+6]])
with TemporaryDirectory() as work:
    folder = Path(work)
    jobfile = folder/"job.json"
    jobfile.write_text(json.dumps(study))
    plan = folder/"plan.zip"
    process_files.write(plan,[("test",jobfile)],source="synthetic")
    jobfile.write_text(json.dumps(dict(holdout=held,recheck=check)))
    done = folder/"done.zip"
    process_files.write(done,[("test",jobfile)],source="synthetic",previous=plan)
    record = archive.read(done,"test")
    result = record["result"]
    for stage in ("shared_training","shared_joint","shared_recheck"):
        info = result["models"][0][stage]["product_usage"]
        assert info["splits"]<=info["limit"]==1
    first = process_lots.posterior(result)
    after = process_lots.posterior(result,stage="recheck")
    before = first["systems"][0]["models"][0]["boxes"]
    n = after["systems"][0]["models"][0]["boxes"]
    print(R,before,n,after["status"])
    assert before==4 and n==2 and after["status"]=="feasible"
    pred = process_files.remeasure(done,"test",[query],stage="recheck")
    lo,hi = pred["predictions"][0]["counts"]
    assert R-6<=lo<=R<=hi<=R+6
    assert process_files.receiver(done,"test","part",conditioning="recheck")["table"]==after["systems"][0]["table"]
    study = record["input"]["arguments"]
    bundle = process_film.bind(study=study,system_id="part",conditioning="recheck",enclose=True,
        films=[dict(device="coating",samples=[sample])],max_samples=n)
    path = dict(power_W=.001,jones=[[1,0],[0,0]],steps=[dict(channel="coating.front.T",
        ray=dict(sample,polarization="jones"))])
    rows = [dict(id="A",paths=[dict(path,port="+",responsivity_A_W=.7)],limits_A=[0,.001])]
    hot = process_feedback.solve(bundle=bundle,paths=[path],rows=rows,source="synthetic",steps=3,
        layers=[dict(device="coating",layer=0,max_rise_K=50,dn_K_inv=.001)],response_K_W=[[30000]])
    options = [dict(query,id="repeat",cost=1,error_counts=1)]
    report = process_files.plan_counts(done,"test",[dict(bundle=hot["bundle"],rows=rows)],
        options,1,stage="recheck",max_product_splits=2,per_system=True)
    plan = report["plan"]
    print(plan["product_usage"])
    assert plan["product_usage"]["splits"]<=2 and not plan["excluded_regions"]
    bands = plan["options"][0]["predictions"]
    assert any(b["counts"][0]<=R<=b["counts"][1] for b in bands.values())
    assert all(lo<=b["counts"][0]<=b["counts"][1]<=hi for b in bands.values())
receiver = hot["receiver"]
assert receiver["conditioning"]["recheck"]==check and len(receiver["cells"])==n
rise = 0
for _ in range(20):
    r,t = airy(76.5,400,rise)
    rise = 30*(1-r-t)
cell, = [c for c in receiver["cells"] if c["point"][1]==1.5]
a,b = cell["channels"][0]["predicted_A"]
print(rise,.0007*t,a,b)
assert a<=.0007*t<=b
study["recheck"]["queries"][0]["time_s"] = 11
try:
    process_lots.solve(**study)
except ValueError as exc:
    assert "outside profile_times_s" in str(exc)
else:
    raise AssertionError("extrapolated line profile")
