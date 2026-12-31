"""Individually achievable transmissions can be incompatible on one lot."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from math import sin,pi
from os_photonics import process_files,process_film,archive
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["models"] = study["models"][1:]
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
job = study["job"]
job["resolution_nm"] = 10
sample = dict(wavelength_nm=400,angle_deg=0)
systems = []
for key,sign in [("plus",1),("minus",-1)]:
    systems.append(dict(id=key,same_lot="C",source="synthetic",export_table=True,
        export_process_boxes=True,layer_radius_nm=[5],resolution_nm=.5,
        latent_axes=[dict(job="layer:0",system="layer:0",sign=sign)],
        stacks=[dict(job["stacks"][0],method="taylor")],
        rows=[dict(id="T",device="coating",quantity="T",limits_W=[0,1],
                   samples=[dict(sample,polarization="s",power_W=1)])]))
study.update(calibration_ranges=True,process_regions=True,systems=systems,
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[1000]*2,
                             dark_counts=[0]*2,drift_counts_s=[0]*2)])
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
study["raw_csv"] = dict(source="synthetic",text=header+"open,M,0,,,1,1000,0\na,M,0,A,witness,,500,500\n")
held = dict(source="synthetic",text=header+"c,M,1,C,witness,,500,500\n")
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
    path = dict(power_W=1,jones=[[1,0],[0,0]],steps=[dict(channel="coating.front.T",
        ray=dict(sample,polarization="jones"))])
    # T increases on 70..80 nm. Both parts would need d >= 78 nm
    # while d1 + d2 = 150 nm.
    def transmission(d):
        return 1/(1+(.75*sin(4*pi*d/400))**2)
    row = dict(id="signal",paths=[path],limits_W=[transmission(78),1])
    requests = []
    for system in systems:
        bundle = process_film.bind(study=inputs,system_id=system["id"],conditioning="joint",enclose=True,
                                   films=[dict(device="coating",samples=[sample])])
        requests.append(dict(bundle=bundle,rows=[row]))
    q = dict(id="test",cost=1,error_counts=1,lot="C",row="witness",instrument="M",time_s=2)
    def check(limit):
        out = process_files.plan_counts(done,"test",requests,[q],1,max_joins=limit)
        print(out["regions"],out["join_usage"])
        return out["regions"][0]
    result = check(4096)
    assert result["decisions"]==["unresolved"]*2 and result["decision"]=="fail"
    assert check(1)["joint_cells"]=="budget"
    row["limits_W"] = [transmission(75),1]
    assert check(4096)["joint_cells"]=="possible"
