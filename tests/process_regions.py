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

# A fitted repeat uses the same power, even after removing the raw files.
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import process_files

study["max_groups"] = 7
study["shared_instruments"][0]["valid_s"] = [0,20]
held = raw.pop("holdout")
with TemporaryDirectory() as work:
    folder = Path(work)
    job = folder/"job.json"
    job.write_text(json.dumps(study))
    plan = folder/"plan.zip"
    process_files.write(plan,[("test",job)],source="synthetic")
    job.write_text(json.dumps(dict(holdout=held)))
    archive = folder/"archive.zip"
    process_files.write(archive,[("test",job)],source="synthetic",previous=plan)
    job.unlink()
    query = dict(instrument="M",lot="C",row="witness",time_s=4)
    queries = [query,dict(query,time_s=7),dict(query,time_s=21)]
    cli = [sys.executable,"-BI","-m","os_photonics.process_files","remeasure",str(archive),"test"]
    payload = dict(queries=queries,lp_limits=dict(max_solves=16))
    updated = json.loads(subprocess.check_output(cli,input=json.dumps(payload),text=True,env={"PATH":""}))
    assert updated==process_files.remeasure(archive,"test",**payload)
    assert updated["lp_usage"]["solves"]==16
    a,b,c = updated["predictions"]
    print(a,b,c)
    assert all(abs(x-y)<1e-9 for x,y in zip(a["counts"],[count(78,4)-2,count(78,4)+2]))
    assert b["counts"][0]<=count(78,7)<=b["counts"][1]
    assert c["reason"]=="outside_valid_s"
    assert updated["regions"][2]["predictions"][1]["counts"][1]<a["counts"][1]-3*.425

    # At t=7 and t=10 a common drift imposes c10 = 2*c7 - c4.
    # Both 290 and 275 are possible in isolation but impossible together.
    job_queries = [queries[1],dict(query,time_s=10)]
    def joint(windows):
        return process_files.remeasure(archive,"test",job_queries,windows=windows,
                                       lp_limits=dict(max_solves=20))
    early = joint([[290,290],None])
    later = joint([None,[275,275]])
    assert early["joint"]["status"]==later["joint"]["status"]=="possible"
    l,h = early["predictions"][1]["counts"]
    print("conditional",l,h)
    assert l>=580-a["counts"][1]-1e-10 and h<=580-a["counts"][0]+1e-10
    impossible = joint([[290,290],[275,275]])
    assert impossible["joint"]["status"]=="excluded" and not impossible["regions"]
    assert len(impossible["joint"]["excluded_regions"])==4
    assert all(x["reason"]=="incompatible_windows" for x in impossible["predictions"])
    assert impossible["lp_usage"]["solves"]==4

    # Independent meter with twice the gain, sharing the optical fraction.
    # At t=0 neither drift term contributes.
    study["shared_instruments"].append(dict(study["shared_instruments"][0],id="N",gain_counts=[2000]*2))
    raw["text"] += "Nopen,N,0,,,1,2000,0\n"
    raw["replicates"] = "joint"
    raw["text"] += "Nr,N,0,A,witness,,600,500\n"
    job.write_text(json.dumps(study))
    plan = folder/"pair.zip"
    process_files.write(plan,[("test",job)],source="synthetic")
    job.write_text(json.dumps(dict(holdout=held)))
    pair = folder/"pair-held.zip"
    process_files.write(pair,[("test",job)],source="synthetic",previous=plan)
    sample = dict(query,time_s=0)
    checks = [sample,dict(sample,instrument="N")]
    reply = process_files.remeasure(pair,"test",checks,windows=[[290,290],None])
    assert reply["predictions"][1]["counts"]==[580,580]
    bad = process_files.remeasure(pair,"test",checks,windows=[[290,290],[581,581]])
    assert bad["joint"]["status"]=="excluded"
