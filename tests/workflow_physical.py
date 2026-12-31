"""Installed CLI with finite edges, native thermal feedback and changing port count."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("edges","dynamic","regroup"):
    raw = subprocess.check_output(cmd+["--example",name])
    assert json.loads(raw)==workflow.example(name)
    result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
    if name=="edges":
        for n in (1,2,4):
            patch = result["patch"+str(n)]
            assert patch["layers"]==result["periodic"]["layers"]
            assert patch["periods"]==n and not patch["grid_refinement_verified"]
            gates = result["gate"+str(n)]["results"]
            values = [g["fine"]["energy_J"] for g in gates]
            assert all(g["complete"] for g in gates) and min(values)>0 and values[0]!=values[1]
            print(n,patch["status"],patch["max_change"],values)
    elif name=="dynamic":
        for key in ("switched","thermal"):
            r = result[key]
            assert r["status"]=="solved" and abs(r["budget"]["residual_J"])<1e-27
            print(key,r["gates"][0]["energy_J"])
        np.testing.assert_allclose(result["switched"]["gates"][0]["energy_J"],
                                   5.10857445089627e-15,rtol=1e-11)
        assert result["thermal"]["history"][-1]["held_K"]>300.
    else:
        rows = result["fiber"]["samples"]
        assert [r["native_port_counts"] for r in rows]==[[6,6],[2,2]]
        assert result["receiver"]["uncovered_incident_power"]==0
        print(name,[r["min_cosines"] for r in rows])
