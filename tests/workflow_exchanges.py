"""Installed workflow discovery, CLI and retarded rerun with both peers."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("finite_body","cooling","resume_exposure_train"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw)==json.loads(json.dumps(workflow.example(name)))
    out = json.loads(subprocess.check_output(cmd,input=raw))
    assert out["status"]=="completed"
    result = out["results"]
    print(name,result["status"])
    if name=="finite_body":
        assert result["status"]=="converged"
        assert result["ledger"]["omitted_W"]>0
    elif name=="cooling":
        assert result["status"]=="computed"
        assert len(result["steps"])==4 and result["steps"][1]["max_slip_m"]>0
    else:
        assert out["executed"]==["pause","case"]
        assert result["status"]=="solved" and len(result["gates"])==3
        assert result==workflow.solve(**workflow.example("exposure_train"))["results"]
