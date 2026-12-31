"""Resolve and execute installed examples with both peer engines."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("moving_body","imaging","slide"):
    job = subprocess.check_output(cmd+["--example",name])
    assert json.loads(job)==json.loads(json.dumps(workflow.example(name)))
    result = json.loads(subprocess.check_output(cmd,input=job))
    assert result["status"]=="completed"
    r = result["results"]
    print(name,r["status"])
    if name=="moving_body":
        assert r["status"]=="computed" and len(r["history"])==3
        assert r["history"][0]["ledger"]["omitted_W"]>0
    elif name=="imaging":
        assert r["status"]=="solved" and len(r["pulses"])==2
        assert r["readout"]["photo_C"]
    else:
        assert r["status"]=="computed" and r["steps"][-1]["time_s"]>0
