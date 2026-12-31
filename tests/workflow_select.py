"""Minimum install. Fabricated stacks feed holdout and system readings."""
import json
import subprocess
import sys
from os_photonics import workflow, study

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = json.loads(subprocess.check_output(cmd+["--example","coating"]))
assert job == workflow.example("coating")
result = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
peak = result.pop("peak_spool_bytes")
assert result == workflow.solve(steps=job["steps"], outputs=job["outputs"])
values = result["results"]
assert values["feasible"] == ["D300","D150"]
report = values["receiver"]
assert report["status"] == "none_pass"
a,b = report["products"][:2]
assert a["holdout"]=="pass" and a["failed"]==["signal"]
assert b["holdout"]=="fail" and b["failed"]==["pump"]
saved = study.record(dict(utility="workflow", arguments=job),source="synthetic")
assert study.replay(saved,atol=0,rtol=0)["matches"]
print(peak, report["status"])

# Reuse the same two scalars from a many-ray solution. Check Fresnel R independently.
n = 4096
ray = dict(wavelength_nm=600,angle_deg=0,polarization="s",power_W=1/n,
           point_m=[0,0,0],band="probe")
beam = dict(stack=dict(substrate_n=1.5,layers=[]), source="synthetic",
            rays=[dict(ray,wavelength_nm=500+i/n*100) for i in range(n)])
steps = [dict(id="beam",call="kernel.beam",arguments=beam)]
ref = {"$result":["beam","bands","probe","reflected_W"]}
outputs = [ref,ref,{"$result":["beam","samples",n-1,"R"]}]
case = dict(steps=steps,outputs=outputs,spool_bytes=100,select_spool=True)
value = workflow.solve(**case)
size = value["peak_spool_bytes"]
assert value["results"] == workflow.solve(steps=steps,outputs=outputs)["results"]
assert all(abs(v-.04)<1e-14 for v in value["results"])
assert size == sum(len(json.dumps(x)) for x in value["results"][1:])
print(n, size, value["results"])
for change in [dict(spool_bytes=size-1),dict(select_spool=False)]:
    try:
        workflow.solve(**dict(case,**change))
    except ValueError as exc:
        assert "spool_bytes" in str(exc)
    else:
        raise AssertionError(change)

from pathlib import Path
reader = Path(__file__).resolve().parents[1]/"examples"/"read_coating.py"
def audit():
    return json.loads(subprocess.check_output([sys.executable,"-IS",str(reader)],
                                              input=json.dumps(saved).encode()))
rows = audit()
error = max(abs(row[key]) for row in rows for key in ("delta_R_W","delta_T_W"))
assert len(rows)==8 and error<1e-17
print(len(rows), error)
saved["result"]["results"]["receiver"]["products"][0]["bands"][0]["known_T_W"] += 1e-5
assert abs(audit()[0]["delta_T_W"]+1e-5)<1e-17
