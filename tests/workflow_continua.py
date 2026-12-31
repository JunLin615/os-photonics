"""Installed and editable JSON requests. Optional numerical dependencies."""
from importlib.util import find_spec
import json
import subprocess
import sys
from os_photonics import workflow

assert "film_frozen.amend" in workflow.catalog()
cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("window_chain","envelope_camera","bridge_bias","supplier_fringe","adaptive_wafer"):
    request = subprocess.check_output(cli+["--example",name])
    result = json.loads(subprocess.check_output(cli,input=request))
    print(name,result["status"],result.get("dependency"))
    if result["status"]=="missing_dependency":
        assert find_spec(result["dependency"]) is None and name!="adaptive_wafer"
        continue
    assert result["status"]=="completed",result
    r = result["results"]
    if name=="window_chain":
        assert abs(r["balance_W"])<1e-10 and r["radiated_W"]>0
    elif name=="envelope_camera":
        assert abs(r["residual_J"])<1e-10*r["incident_J"]
    elif name=="bridge_bias":
        assert len(r["history"])==2 and abs(r["history"][1]["total_balance_J"])<1e-30
    elif name=="supplier_fringe":
        assert abs(r["beams"][0]["detected_W"][0]-.818309886183791)<1e-12
    else:
        assert r["packet"]["schema"]=="wafer-campaign/6"
