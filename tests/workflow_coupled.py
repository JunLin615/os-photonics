"""Exercise installed workflows against the independent component checks."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("conical","echo_meter","hot_fiber"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw) == workflow.example(name)
    result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
    if name=="conical":
        camera = result["camera"]
        assert camera["response_status"]==["unresolved"]*3
        values = [r["fine"]["energy_J"] for r in camera["results"]]
        np.testing.assert_allclose(values,[5.21738e-26,2.57139e-26,4.36027e-24],rtol=3e-6)
        print(name,values)
    elif name=="echo_meter":
        a,b = [result[k] for k in ("loop0","loop2")]
        assert all(0<y<x for x,y in zip(a["tails"],b["tails"]))
        diff = np.subtract(b["readout"]["charge_C"],a["readout"]["charge_C"])
        assert abs(diff[0])>0
        print(name,diff,a["tails"],b["tails"])
    else:
        fiber = result["fiber"]
        assert fiber["status"]=="converged"
        heat = sum(fiber["thermal"]["environment_W"])
        np.testing.assert_allclose(heat,96.338193e-9,rtol=1e-7)
        print(name,heat)

# Receiver feedback, uncertain sensor readout and missing guide frequencies.
for name in ("link","sensor_plate","inertia"):
    job = json.loads(subprocess.check_output(cmd+["--example",name]))
    assert job==json.loads(json.dumps(workflow.example(name)))
    args = job["steps"][0]["arguments"]
    if name=="inertia":
        args["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
    result = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))["results"]
    print(name,result["status"])
    if name=="link":
        e = result["energy"]
        assert result["status"]=="computed"
        assert min(e["in_flight_J"],e["dispersive_J"],e["receiver_mapped_J"])>0
        assert abs(e["path_residual_J"])<1e-24
    elif name=="sensor_plate":
        assert result["status"]=="solved" and result["readout"]
        assert result["all_visits_J"]>result["detector_J"]>0
        assert abs(result["optical_residual_J"])<1e-25
    else:
        assert result["status"]=="incomplete" and not result["steps"]
        assert result["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
