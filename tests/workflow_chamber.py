"""Installed paired engines, through JSON CLI from outside the source tree."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("motion","bonded","finite_beam","hot_beam"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw)==workflow.example(name)
    result = json.loads(subprocess.check_output(cmd,input=raw))
    assert result["status"]=="completed"
    r = result["results"]
    print(name,r["status"])
    if name=="motion":
        assert r["status"]=="solved" and abs(r["budget"]["flight_check_J"])<1e-26
        assert r["budget"]["in_flight_J"]>0 and len(r["geometry"])>1
    if name=="bonded":
        assert r["status"]=="converged" and len(r["returned"]["shared_solid"]["cuts"])==4
    if name=="finite_beam":
        assert r["status"]=="within_tolerance" and len(r["results"])==2
        assert not r["grid_refinement_verified"]
    if name=="hot_beam":
        print(r["history"])
        assert r["status"]=="converged" and len(r["history"])>1
        assert r["history"][-1]["omitted_W"]>r["history"][-1]["mapped_W"]>0
