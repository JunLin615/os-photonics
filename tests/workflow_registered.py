"""Installed physical examples, run outside the repository with both peers."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("hot_patch","supported","zones","mounted"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw)==workflow.example(name)
    r = json.loads(subprocess.check_output(cmd,input=raw))["results"]
    print(name,r["status"],r.get("max_change"),r.get("temperature_K"))
    if name=="hot_patch":
        print(r["history"],r["optical"]["max_change"])
        assert r["status"]=="converged" and len(r["history"])>1
    if name=="supported":
        assert not r["grid_refinement_verified"] and sum(r["fine"]["heat_W"])>0
    if name=="zones":
        assert r["status"]=="solved" and abs(r["budget"]["residual_J"])<1e-26
        assert r["temperature_K"][0]>r["temperature_K"][1]>300
    if name=="mounted":
        assert r["status"]=="converged"
        line = r["output_power"]["receiver"]["lines"][0]
        assert min(line["radiation_W"][k] for k in ("gap1","gap3"))>0
