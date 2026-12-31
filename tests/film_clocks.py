"""Sparse shot replay, equal marginals with opposite pairing and missing rows."""
import json
import subprocess
import sys
from os_photonics import film_clocks, workflow

args = dict(shots=list("1234"),gates=["a","b"],source="generated",permission="test",kind="synthetic")
csv = "gate,shot,offset_s\na,1,0\na,2,1\na,3,0\nb,2,1\nb,1,0\n"
rules = [dict(weights=[1,-1],limits_C=[0,0]),dict(weights=[1,1],limits_C=[1,2])]

def check(text):
    log = film_clocks.ingest(**args,csv_text=text)
    assert log["missing"]=={"3":["b"],"4":["a","b"]}
    records,tables = [],{}
    for g,law in log["laws"].items():
        assert law["probabilities"]==[.5,.5]
        records.append(dict(id=g,jitter=law,lot="lot",split="system"))
        tables[g] = dict(comb_nodes=[dict(jitter=law,samples=[dict(charge_C=x) for x in (0,1)])])
    report = dict(records=records,tables=tables,status="synthetic",meshes=dict(lot=dict(labels=[],nodes=[[]])))
    return film_clocks.replay(clocks=log,report=report,rules=rules)["nodes"][0]

assert check(csv)==dict(node=[],passed=["2"],complete_fraction=.5,planned_fraction=[.25,.75])
assert check(csv.replace("b,2,1","b,2,0").replace("b,1,0","b,1,1"))["planned_fraction"]==[0,.5]
for bad in ("a,2,1","a,5,1","c,3,1","b,3,nan","b,3"):
    try:
        film_clocks.ingest(**args,csv_text=csv+bad)
    except ValueError:
        continue
    raise AssertionError(bad)
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cmd+["--example","clock_log"])
assert json.loads(job)==workflow.example("clock_log")
out = json.loads(subprocess.check_output(cmd,input=job))["results"]
print(out["study_status"],out["nodes"][0])
assert out["study_status"]=="midpoint_mismatch"
assert out["clocks"]["missing"]=={"5":["late"]}
assert len(out["nodes"])==8
