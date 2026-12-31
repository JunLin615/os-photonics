"""Choose repeat counts by conflicting hot receiver decisions, offline."""
from cmath import exp
from math import pi
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import archive,process_files,process_film,process_feedback
from os_photonics.utilities import guide


def airy(n):
    n = n+.04j
    q = exp(2j*pi*n*75/600)
    r = (1-n)/(1+n)
    return abs(r*(1-q*q)/(1-r*r*q*q))**2


study = guide("process_lots")["example"]
for model in study["models"]:
    model["indices"]["H"] = [float(model["id"]),.04]
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
job = study["job"]
job["layer_radius_nm"] = [0]
job["stacks"][0]["method"] = "taylor"
sample = dict(wavelength_nm=600,angle_deg=0)
study.update(process_regions=True,calibration_ranges=True,systems=[dict(id="part",same_lot="C",
    source="synthetic",export_table=True,export_process_boxes=True,stacks=job["stacks"],
    resolution_nm=.25,layer_radius_nm=[0],rows=[dict(id="T",device="coating",quantity="T",
        limits_W=[0,.001],samples=[dict(sample,polarization="s",power_W=.001)])])],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[1000,1000],
                             dark_counts=[0,0],drift_counts_s=[0,0],valid_s=[0,10])])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
study["raw_csv"] = dict(source="synthetic",text=header+"open,M,0,,,1,1000,0\na,M,0,A,witness,,250,200\n")
held = dict(source="synthetic",text=header+"c,M,1,C,witness,,250,200\n")
with TemporaryDirectory() as work:
    folder = Path(work)
    jobfile = folder/"job.json"
    jobfile.write_text(json.dumps(study))
    plan = folder/"plan.zip"
    process_files.write(plan,[("test",jobfile)],source="synthetic")
    jobfile.write_text(json.dumps(dict(holdout=held)))
    done = folder/"done.zip"
    process_files.write(done,[("test",jobfile)],source="synthetic",previous=plan)
    inputs = archive.read(done,"test")["input"]["arguments"]
    bundle = process_film.bind(study=inputs,system_id="part",conditioning="joint",enclose=True,
                               films=[dict(device="coating",samples=[sample])])
    path = dict(power_W=.001,jones=[[1,0],[0,0]],steps=[dict(channel="coating.front.T",
        ray=dict(sample,polarization="jones"))])
    row = dict(id="signal",paths=[dict(path,port="+",responsivity_A_W=.7)],limits_A=[.00047,.001])
    hot = process_feedback.solve(bundle=bundle,paths=[path],rows=[row],source="synthetic",steps=3,
        layers=[dict(device="coating",layer=0,max_rise_K=10,dn_K_inv=.001)],response_K_W=[[30000]])
    relaxed = dict(row,limits_A=[0,.001])
    requests = [dict(bundle=bundle,rows=[relaxed]),dict(bundle=hot["bundle"],rows=[row])]
    q = dict(id="precise",cost=3,error_counts=1,lot="C",row="witness",instrument="M",time_s=5)
    options = [dict(q,id="late",time_s=11,cost=1),dict(q,id="wide",error_counts=100,cost=1),
               q,dict(q,id="fit",lot="A",cost=2)]
    payload = dict(receivers=requests,options=options,budget=3,lp_limits=dict(max_solves=12))
    cli = [sys.executable,"-BI","-m","os_photonics.process_files","plan-counts",str(done),"test"]
    out = json.loads(subprocess.check_output(cli,input=json.dumps(payload),text=True,env={"PATH":""}))
    result = out["plan"]
    print(out["regions"],result)
    assert result["selected"]==["fit"] and result["cost"]==2 and result["remaining"]==[]
    assert out["lp_usage"]["solves"]==12
    assert [x["separated"] for x in result["options"]]==[0,0,1,1]
    assert [r["decisions"] for r in out["regions"]]==[["pass","pass"],["pass","fail"]]
    for r in out["regions"]:
        lo,hi = result["options"][2]["predictions"][r["id"]]["counts"]
        assert lo<=1000*airy(float(r["model"]))<=hi
    requests[1]["rows"] = [relaxed]
    assert process_files.plan_counts(done,"test",**payload)["plan"]["selected"]==[]
    # An unresolved receiver keeps the self-pair even with a precise meter.
    requests[1]["rows"] = [dict(row,uncovered_A=.001)]
    partial = process_files.plan_counts(done,"test",**payload)["plan"]
    assert partial["remaining"]==[["0","0"],["1","1"]]
    try:
        process_files.plan_counts(done,"test",**payload,max_pairs=2)
    except ValueError as exc:
        assert "max_pairs" in str(exc)
    else:
        raise AssertionError("missing pair budget check")
