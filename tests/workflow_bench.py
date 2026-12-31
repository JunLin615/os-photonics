"""Check gated bench charge at two injected process and calibration points."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import film_lots, space_feedback, workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","bench"])
job = json.loads(raw)
args = job["steps"][0]["arguments"]
assert job == workflow.example("bench")
result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
assert result["status"]=="conditional"
# The observation system changes, the training posterior and blind readings cannot.
previous = film_lots.solve(**film_lots.example())
assert result["posterior"] == previous["posterior"]
bench = args["exposures"]["bench"]
for lot, axis, clock in (("A",-.5,25),("B",.5,75)):
    assert result["bands"][lot+"blind"]==previous["bands"][lot+"blind"]
    table = result["tables"][lot+"system"]
    assert 0 < table["max_feedback_residual_sqrt_W"] <= bench["feedback"]["tolerance_sqrt_W"]
    # Independent rectangular integration. Identity analyzer at 2 A/W.
    film = dict(bench["film"],process=dict(batch=dict(scale=1+axis*.04)))
    closed = space_feedback.solve(film=film,**bench["feedback"])
    assert closed["status"] == "converged"
    charge = 0.
    for i,dt in ((1,2e-6),(2,1e-6)):
        fields = closed["history"][i]["bench"]["windows"][2]["received"]
        charge += dt*2*sum(abs(complex(*z))**2 for z in fields)
    k = int(axis>0)
    ideal = sum(table["current_A"][k:k+2])/2+table["midpoint_delta_A"][k]
    # The fitted dark current is tiny but contributes once per gate.
    delta = ideal*3e-6-charge
    print("fitted minus zero-dark C",delta)
    assert abs(delta-args["models"]["T"]["dark_A"]*3e-6) < 1e-22
    raw_C = (charge+3e-6*2e-6)/(1-.0002*clock)
    low,high = result["bands"][lot+"system"]["charge_C"]
    assert low<raw_C<high
    print(lot,low,raw_C,high,table["max_feedback_residual_sqrt_W"])

record = next(r for r in args["records"] if r["id"]=="Asystem")
scenario = args["lots"]["A"]["center"]
trajectory = film_lots._trajectory(bench,scenario)
for modes in ([2,3],[4,4],[4,6]):
    with np.testing.assert_raises(ValueError):
        film_lots._gate(trajectory,args["models"]["T"],dict(record,detector=dict(sp_modes=modes,angle_deg=0)))
with np.testing.assert_raises_regex(ValueError,"unresolved_feedback"):
    film_lots._trajectory(dict(bench,feedback=dict(bench["feedback"],max_passes=1)),scenario)
