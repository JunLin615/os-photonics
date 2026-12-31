"""Installed synthetic CSV -> two-dimensional fabrication -> folded delayed return."""
from hashlib import sha256
import json
import subprocess
import sys

from os_photonics import workflow, space_feedback, space_relay

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","relay"])
job = json.loads(raw)
assert workflow.example("relay")==job
out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
log, path, lots = [s["arguments"] for s in job["steps"]]
assert out["csv_sha256"]==sha256(log["csv_text"].encode()).hexdigest()
result = out["lots"]
assert result["status"]=="conditional" and len(result["cells"])==6
assert result["followup"]["recommended"]==["real","imag"]
assert all(result["bands"][k+"blind"]["check"]=="inside" for k in ("A","B"))
assert abs(out["relay"]["delay_s"]-3.05e-3/299792458)<1e-24
# Compare with a direct hot trajectory at known injected manufacturing points.
bench = space_relay.bench(**path)
exposure = lots["exposures"]["bench"]
feedback = dict(exposure["feedback"],bench=bench)
for lot, scale, clock in (("A",.98,25),("B",1.02,75)):
    record = result["tables"][lot+"system"]
    assert record["max_feedback_residual_sqrt_W"] <= feedback["tolerance_sqrt_W"]
    film = dict(exposure["film"],process=dict(batch=dict(scale=scale)))
    direct = space_feedback.solve(film=film,**feedback)
    assert direct["status"]=="converged"
    # 4–7 us shutter clips two bins. Detector is the last pair.
    charge = 0.
    for k, dt in ((1,2e-6),(2,1e-6)):
        values = direct["history"][k]["bench"]["received"][-2:]
        charge += dt*2*sum(abs(complex(*z))**2 for z in values)
    raw_C = (charge+3e-6*(lots["models"]["T"]["dark_A"]+2e-6))/(1-.0002*clock)
    lo,hi = result["bands"][lot+"system"]["charge_C"]
    print(lot,lo,raw_C,hi,record["max_feedback_residual_sqrt_W"])
    assert lo<raw_C<hi
