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
study["systems"].append(dict(study["systems"][0],id="other"))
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
    # Both candidate materials fail the kit, but opposite parts are usable.
    other = process_film.bind(study=inputs,system_id="other",conditioning="joint",enclose=True,
                              films=[dict(device="coating",samples=[sample])])
    kit = requests+[dict(bundle=other,rows=[dict(row,limits_A=[0,.00047])])]
    joint = process_files.plan_counts(done,"test",kit,options,3)
    assert all(r["decision"]=="fail" for r in joint["regions"]) and not joint["plan"]["selected"]
    split = process_files.plan_counts(done,"test",kit,options,3,per_system=True,max_pairs=2)
    print(split["regions"],split["plan"]["by_system"])
    assert [r["by_system"] for r in split["regions"]]==[
        dict(part="pass",other="fail"),dict(part="fail",other="pass")]
    assert split["plan"]["selected"]==["fit"] and split["plan"]["separated"]==2
    assert split["plan"]["by_system"]=={k:dict(pairs=1,separated=1) for k in ("part","other")}
    weighted = process_files.plan_counts(done,"test",kit,options,3,per_system=True,
                                         system_weights=dict(part=4,other=1))["plan"]
    assert weighted["separated_weight"]==weighted["total_weight"]==5
    assert weighted["separated"]==2 and weighted["selected"]==["fit"]
    assert weighted["ticket"]["sha256"]!=split["plan"]["ticket"]["sha256"]
    for invalid in (dict(part=2),dict(part=0,other=1),dict(part=True,other=2)):
        try:
            process_files.plan_counts(done,"test",kit,options,3,per_system=True,system_weights=invalid)
        except ValueError as err:
            assert "system_weights" in str(err)
        else:
            raise AssertionError("invalid part weight")
    short = process_files.plan_counts(done,"test",kit,options,1,per_system=True)
    assert short["plan"]["remaining"]==[["0","1","part"],["1","0","other"]]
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

    # Re-open from immutable archives, re-bind and select using the balance.
    def append(previous,label,cost,window,**fields):
        acquired = dict(id=label,cost=cost,kind="synthetic",source="synthetic",
                        queries=[dict(lot="C",row="witness",instrument="M",time_s=5)],windows=[window])
        jobfile.write_text(json.dumps(dict(fields,round=acquired)))
        dest = folder/(label+".zip")
        process_files.write(dest,[("test",jobfile)],source="synthetic",previous=previous)
        return dest

    one = append(done,"survey",1,[0,500],budget=2)
    second = archive.read(one,"test")["input"]["arguments"]
    updated = process_film.bind(study=second,system_id="part",conditioning="recheck",enclose=True,
                                films=[dict(device="coating",samples=[sample])])
    hot = process_feedback.solve(bundle=updated,paths=[path],rows=[row],source="synthetic",steps=3,
        layers=[dict(device="coating",layer=0,max_rise_K=10,dn_K_inv=.001)],response_K_W=[[30000]])
    request = dict(bundle=hot["bundle"],rows=[row])
    def select(opts):
        return process_files.plan_counts(one,"test",[request],opts,3,stage="recheck")["plan"]
    plan = select(options)
    print(plan["account"],plan["remaining"])
    assert plan["account"]==dict(total=2,spent=1,remaining=1) and not plan["selected"] and plan["remaining"]
    assert select([dict(q,cost=1)])["selected"]==["precise"]
    two = append(one,"precise",1,[166,168])
    after = archive.read(two,"test")
    assert len(after["result"]["recheck"]["rounds"])==2 and len(second["recheck"]["rounds"])==1
    assert after["result"]["protocol_sha256"]==inputs["protocol_sha256"]
    query = second["recheck"]["rounds"][0]["queries"]
    answer = process_files.remeasure(two,"test",query,stage="recheck")
    assert list(answer["conditioning"]["retained"])==["1.6"]
    invalid = append(two,"extra",1,[0,500])
    try:
        archive.read(invalid,"test")
    except ValueError as exc:
        assert "exceed the repeat budget" in str(exc)
    else:
        raise AssertionError("repeat budget was reset")

    # A narrow heating hull preserves the disagreement. Opposite misses
    # on a wider hull still permit passing mixtures.
    def mixed(power,limits):
        alt = dict(path,power_W=power)
        rows = [[dict(row,limits_A=limits,paths=[dict(p,port="+",responsivity_A_W=.7)])]
                for p in (path,alt)]
        hot = process_feedback.solve(bundle=bundle,illumination_vertices=[[path],[alt]],
            rows=rows,source="synthetic",steps=3,layers=[dict(device="coating",layer=0,
            max_rise_K=10,dn_K_inv=.001)],response_K_W=[[30000]])
        return process_files.plan_counts(done,"test",[dict(bundle=hot["bundle"],rows=rows)],options,3)
    narrow = mixed(.00099,[.00047,.001])
    print(narrow["regions"])
    assert [r["decision"] for r in narrow["regions"]]==["pass","fail"]
    assert narrow["plan"]["selected"]==["fit"]
    wide = mixed(.0003,[.00025,.0003])
    assert all(v["acceptance"]=="fail" for v in wide["receivers"][0]["result"]["vertices"])
    assert all(r["decision"]=="unresolved" for r in wide["regions"])

    # The meter only needs to supply keyed counts and their source.
    ticket = select([dict(q,cost=1)])["ticket"]
    raw = dict(id="acquired",ticket=ticket,counts=dict(precise=167),source="synthetic",kind="synthetic")
    jobfile.write_text(json.dumps(dict(round=raw)))
    observed = folder/"observed.zip"
    process_files.write(observed,[("test",jobfile)],source="synthetic",previous=one)
    replay = process_files.remeasure(observed,"test",query,stage="recheck")
    assert replay["predictions"]==answer["predictions"]
    assert replay["conditioning"]["recheck"]["rounds"][-1]==raw
    stale = process_files.write(folder/"stale.zip",[("test",jobfile)],source="synthetic",previous=two)
    assert "another study or round" in stale["entries"][0]["error"]
    ticket["data"]["options"][0]["time_s"] = 6
    jobfile.write_text(json.dumps(dict(round=raw)))
    invalid = process_files.write(folder/"edited.zip",[("test",jobfile)],source="synthetic",previous=one)
    assert "invalid repeat ticket" in invalid["entries"][0]["error"]

# Two distinct count tests at equal cost. One separates two low-cost
# conflicts, the other saves a single higher-value part.
from os_photonics.process_protocol import choose
cases = [dict(id=i,option_counts=[dict(counts=[a,a]),dict(counts=[b,b])])
         for i,a,b in [(0,0,0),(1,10,0),(2,0,10),(3,10,0)]]
pairs = [(0,1,"A"),(0,3,"A"),(0,2,"B")]
opts = [dict(id=i,cost=1,error_counts=0) for i in ("survey","special")]
assert choose(opts,1,cases,pairs=pairs)["selected"]==["survey"]
priority = choose(opts,1,cases,pairs=pairs,system_weights=dict(A=1,B=3))
assert priority["selected"]==["special"] and priority["separated"]==1
assert priority["separated_weight"]==3 and priority["total_weight"]==5
