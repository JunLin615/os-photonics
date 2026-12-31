"""Exact Fréchet limits and equal-weight assignment enumeration."""
from itertools import permutations
import json
import subprocess
import sys
import numpy as np
from os_photonics import film_lots

def study(p,q):
    records,tables = [],{}
    for key,masses in zip("ab",(p,q)):
        law = dict(offsets_s=list(range(len(masses))),probabilities=masses,source="synthetic")
        records.append(dict(id=key,lot="L",split="system",jitter=law))
        tables[key] = dict(comb_nodes=[dict(jitter=law,samples=[
            dict(charge_C=x*1e-17) for x in range(len(masses))])])
    return dict(records=records,tables=tables,meshes=dict(L=dict(labels=[],nodes=[[]])),status="conditional")

args = dict(gates=["a","b"],weights=[1.,1.],limits_C=[1.5e-17,2.5e-17],max_pairs=16)
out = film_lots.joint_jitter(report=study([.2,.8],[.3,.7]),**args)["nodes"][0]
np.testing.assert_allclose([out["minimum"]["probability"],out["independent"],
                            out["maximum"]["probability"]],[.5,.56,.7])
spec = study([.25]*4,[.25]*4)
values = [sum(i+j==2 for i,j in enumerate(order))/4 for order in permutations(range(4))]
out = film_lots.joint_jitter(report=spec,**args)["nodes"][0]
assert out["minimum"]["probability"]==min(values) and out["maximum"]["probability"]==max(values)
assert out["shared_offset"]==.25
assert film_lots.joint_jitter(report=spec,**dict(args,max_pairs=15))["status"]=="unresolved_budget"
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","joint_jitter"])
result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
print(result["status"],result["study_status"],result["nodes"][0])
assert result["status"]=="computed" and result["study_status"]=="midpoint_mismatch"
for row in result["nodes"]:
    for kind in ("shared_offset","independent"):
        assert row["minimum"]["probability"]-1e-12<=row[kind]<=row["maximum"]["probability"]+1e-12

# Three Bernoulli events with all-success probability between sum(p)-2 and min(p).
case = study([.3,.7],[.2,.8])
c = study([.1,.9],[.1,.9])
case["records"].append(dict(c["records"][0],id="c"))
case["tables"]["c"] = c["tables"]["a"]
multi = dict(gates=list("abc"),weights=[1,1,0],limits_C=[1.5e-17,2.5e-17],
             additional=[dict(weights=[0,1,1],limits_C=[1.5e-17,2.5e-17])],max_pairs=8)
row = film_lots.joint_jitter(report=case,**multi)["nodes"][0]
np.testing.assert_allclose([row["minimum"]["probability"],row["independent"],
                            row["maximum"]["probability"]],[.4,.504,.7])
for key in ("minimum","maximum"):
    law = row[key]["coupling"]
    np.testing.assert_allclose([sum(r[-1]*r[i] for r in law) for i in range(3)],[.7,.8,.9])
    assert row[key]["dual_gap"]<1e-12
assert "shared_offset" not in row
assert film_lots.joint_jitter(report=case,**dict(multi,max_pairs=7))["status"]=="unresolved_budget"
