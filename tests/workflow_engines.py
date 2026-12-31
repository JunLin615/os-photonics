"""Installed coupled examples. Check signed contrasts against separate gate hulls."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("fiber","assembly","ghost_error"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw) == workflow.example(name)
    out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
    if name=="fiber":
        assert out["receiver"]["uncovered_incident_power"]==1
        assert out["fiber"]["solved"]==2
    elif name=="assembly":
        pulse = out["pulse"]
        first = pulse["intervals"][0]["mapping"]
        assert 0 < first["mapped_voxel_W"] < first["mapped_W"] < first["source_W"]
        assert pulse["intervals"][-1]["mapping"]["mapped_W"] == 0
    else:
        report = out["study"]["report"]
        assert report["status"]=="conditional"
        assert all(len(c["branches"])==1 for c in out["direct"])
        assert all(len(c["branches"])==2 for c in out["channels"])
        for key,dt in [("assembled",6e-13),("late",2e-13)]:
            row = report["contrasts"][key]
            a,b = [report["bands"][k]["charge_C"] for k in (key,key+"_direct")]
            low,high = row["charge_C"]
            assert 0 < a[0]-b[1] < low < high < a[1]-b[0]
            np.testing.assert_allclose(np.subtract([low,high],row["nominal_C"]),
                                       np.array([-1,1])*6e-6*dt,rtol=1e-11)
            print(key,low,high)
    print(name,"passed")
