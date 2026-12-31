"""Installed instrument examples with actual peer engines and an incomplete band."""
import json
from subprocess import check_output
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for key in ("coated_camera","heated_circuit","flowing_guide"):
    job = json.loads(check_output(cmd+["--example",key]))
    assert job==json.loads(json.dumps(workflow.example(key)))
    if key=="flowing_guide":
        job["steps"][0]["arguments"]["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
    out = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]
    if key=="coated_camera":
        assert out["status"]=="solved" and out["readout"]["photo_C"]
        assert abs(out["residual_J"])<1e-25 and out["mechanical_work_J"]>0
    elif key=="heated_circuit":
        assert out["status"]=="computed" and out["energy"]["load_J"]>0 and out["energy"]["carrier_J"]>0
    else:
        assert out["status"]=="incomplete" and out["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
    print(key,out["status"])
