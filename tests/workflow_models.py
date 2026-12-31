"""Installed entry points, including full maps but only selected disk fields."""
import json
import subprocess
import sys
from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
for operation, path, status in [
    ("supplier_phase.records",["channels",0,"phase","phase_row"],0),
    ("space_field.solve",["status"],"solved"),
    ("film_feedback.screen",["status"],"pass"),
    ("yee_current.solve",["lines",0,"status"],"outside_common_band")]:
    job = json.loads(subprocess.check_output(cmd+["--example",operation]))
    assert job == workflow.example(operation)
    if operation=="yee_current.solve":
        job["steps"][0]["arguments"]["fields"] = True
    job.update(outputs={"$result":["case"]+path}, spool_bytes=64, select_spool=True)
    result = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
    assert result["results"] == status
    print(operation, status, result["peak_spool_bytes"])

# Materialize and solve the same anisotropic part via geometry and explicit cells.
job = workflow.example("tensor")
a = workflow.solve(**job)
b = workflow.solve(**workflow.example("yee_current.solve"))
assert a["results"]["lines"] == b["results"]["lines"]
assert sum(a["results"]["volume_nm3"].values()) == 250000
print("tensor", a["peak_spool_bytes"])
