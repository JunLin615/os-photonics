"""Installed synthetic branches with explicit failed frequency and passive heat."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("camera_ghosts","modal_circuit","elastic"):
    job = json.loads(subprocess.check_output(cmd+["--example",name]))
    assert job==json.loads(json.dumps(workflow.example(name)))
    args = job["steps"][0]["arguments"]
    if name=="elastic":
        args["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
    if name=="modal_circuit":
        job["steps"].append(dict(id="heat",call="patch_circuit.thermal",arguments=dict(
            report={"$result":["case"]},initial_K=[300]*3,capacity_J_K=[1e-14]*3,
            edges_W_K=[[0,1,1e-5],[1,2,1e-5]],sink_W_K=[0]*3,bath_K=300,
            launch_nodes=[0,0],collect_nodes=[2,2],
            segment_nodes=[[[1,2],[1,1,2]],[[1,1,2],[1,2]]])))
        job["outputs"] = dict(run=job["outputs"],net={"$result":["heat"]})
    r = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))["results"]
    if name=="modal_circuit":
        assert r["run"]["status"]=="computed" and r["run"]["charge"]["released_C"]>0
        assert abs(r["net"]["residual_J"])<1e-24
    elif name=="camera_ghosts":
        assert r["status"]=="solved" and r["readout"]["photo_C"]
        assert abs(r["residual_J"])<1e-25
    else:
        assert r["status"]=="incomplete" and not r["steps"]
        assert r["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
    print(name,"passed")
