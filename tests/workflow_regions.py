"""Installed and editable JSON requests. Optional numerical dependencies."""
from importlib.util import find_spec
import json
import subprocess
import sys
from os_photonics import workflow

assert "film_frozen.amend" in workflow.catalog()
cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("side_window","open_guide","local_camera","supplier_area","loaded_bias","swept_wafer"):
    job = subprocess.check_output(cli+["--example",name])
    result = json.loads(subprocess.check_output(cli,input=job))
    print(name,result["status"],result.get("dependency"))
    if result["status"]=="missing_dependency":
        assert find_spec(result["dependency"]) is None
        continue
    assert result["status"]=="completed"
    r = result["results"]
    if name in ("side_window","open_guide"):
        print(r["radiated_W"])
        assert r["radiated_W"]>0 and abs(r["balance_W"])<1e-10
    if name=="swept_wafer":
        assert r["packet"]["schema"]=="wafer-campaign/5" and r["packet"]["boxes"]
    if name=="local_camera":
        print(r["status"],r["flags"])
        assert r["status"]=="solved"
