"""Exhaustive independent quote comparison and acquisition replay."""
from itertools import product
import json
import subprocess
import sys

from os_photonics import film_map, workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","mapped_followup"])
out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
design = out["probes"]
training = out["audit"]
assert not any(row["role"]=="blind" for row in training["observations"])
assert design["best"]==dict(cost=3,selected=["scan"],separated=[0])
assert set(out["updated"]["predictions"])=={"linear"}
assert len(out["updated"]["acquisitions"])==1
assert set(training["predictions"])=={"linear","radial"}
print(design["best"],design["quotes"]["scan"])
args = dict(training=training,design=design,readings={"scan":.8965},source="test",permission="synthetic")
assert film_map.update(**dict(args,readings={"scan":.5}))["status"]=="inconsistent_training"
for invalid in [dict(readings={"inner":100}),dict(design=dict(design,budget=1))]:
    try:
        film_map.update(**dict(args,**invalid))
    except ValueError:
        continue
    raise AssertionError(invalid)

job = workflow.example("mapped_probes")
audit = job["steps"][1]["arguments"]
for row in audit["observations"]:
    row["limits"] = [0,200]
expanded = workflow.solve(**job)["results"]["audit"]
assert len(expanded["predictions"])==4
quotes = design["candidates"]
quotes = quotes+[dict(quotes[-1],id="violet",range_nm=[450,450.1],cost=2)]
for budget in range(11):
    args = dict(training=expanded,budget=budget,candidates=quotes,cost_unit="credits")
    r = film_map.probes(**args,max_states=100)
    options = []
    for flags in product([False,True],repeat=len(quotes)):
        selected = [r["quotes"][q["id"]] for q,f in zip(quotes,flags) if f]
        cost = sum(q["cost"] for q in selected)
        if cost<=budget:
            windows = [q["windows"] for q in selected]
            n = sum(any(w[a][1]<w[b][0] or w[b][1]<w[a][0] for w in windows)
                    for a,b in r["pairs"])
            options.append((n,-cost))
    count,negative = max(options)
    assert r["status"]=="optimal" and r["separated_count"]==[count,count]
    assert r["best"]["cost"]==-negative
    partial = film_map.probes(**args,max_states=1)
    lo,hi = partial["separated_count"]
    assert lo<=count<=hi
