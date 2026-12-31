"""Installed examples for moving optics, support and guide feedback."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("resume_sweep","bent_support","local_contact"):
    raw = subprocess.check_output(cmd+["--example",name])
    job = json.loads(raw)
    assert job==workflow.example(name)
    if name=="local_contact":
        # The full three-bath sequence is covered by hybrid_local.py.
        job["steps"][0]["arguments"]["baths"] = job["steps"][0]["arguments"]["baths"][:1]
    result = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
    assert result["status"]=="completed"
    r = result["results"]
    print(name,r["status"])
    if name=="resume_sweep":
        assert result["executed"]==["pause","case"]
        assert r["status"]=="solved" and r["budget"]["in_flight_J"]>0
        assert r==workflow.solve(**workflow.example("sweep"))["results"]
    elif name=="bent_support":
        assert r["status"]=="converged" and r["mechanics"]["curvature_per_m"]<0
        assert r["ledger"]["unassigned_W"]>1e-9
    else:
        assert r["status"]=="converged"
        assert len(r["steps"][0]["history"][-1]["active_nodes"])==8
