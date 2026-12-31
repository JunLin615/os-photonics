"""Read back installed peer examples, including checkpoint selection on disk."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("resume_transit","resume_motion","support_grid","contact"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw)==workflow.example(name)
    out = json.loads(subprocess.check_output(cmd,input=raw))
    assert out["status"]=="completed"
    r = out["results"]
    print(name,r["status"])
    if name.startswith("resume_"):
        assert out["executed"]==["pause","case"]
        assert r==workflow.solve(**workflow.example(name[7:]))["results"]
    elif name=="support_grid":
        assert r["status"]=="converged"
        assert r["ledger"]["unassigned_W"]>r["ledger"]["added_depth_W"]>0
    else:
        assert r["status"]=="converged" and r["history"][-1]["closed_layers"]==[0,3]
