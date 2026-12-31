"""Offline examples through JSON workflows with installed peer solvers."""
import json
import subprocess
import sys
from os_photonics import workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("shutter","conjugate","track"):
    job = subprocess.check_output(cli+["--example",name])
    assert json.loads(job)==json.loads(json.dumps(workflow.example(name)))
    if name=="track":
        # Exercise the missing line in this smoke. The full transient
        # with 194 THz is checked independently in hybrid_track.py.
        problem = json.loads(job)
        problem["steps"][0]["arguments"]["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
        job = json.dumps(problem).encode()
    answer = json.loads(subprocess.check_output(cli,input=job))
    assert answer["status"]=="completed"
    r = answer["results"]
    print(name,r["status"])
    if name=="shutter":
        assert r["status"]=="solved" and r["interference_J"]>0
        assert sum(r["readout"]["above_threshold"][0])==5
    elif name=="conjugate":
        assert r["status"]=="computed" and r["state"]["node_K"]
        assert sum(r["history"][0]["ledger"]["material_omitted_W"])>0
    else:
        assert r["status"]=="incomplete"
        assert r["attempt"]["mapping"]["receiver"]["uncovered_incident_power"]==9e-6
