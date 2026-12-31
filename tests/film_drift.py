"""Independent polynomial evaluation, LP vertices and post-registration checks."""
from itertools import combinations
import json
from math import comb, isclose
import subprocess
import sys

from os_photonics import film_drift as d, film_yield as y, workflow


controls = [dict(H=[x,0,0,0]) for x in (1,3,.2,2)]
v = [f["H"][0] for f in d.controls(controls,(.1,.7))]
for i in range(101):
    t = .1+.6*i/100
    z = sum(f["H"][0]*comb(3,j)*t**j*(1-t)**(3-j) for j,f in enumerate(controls))
    assert min(v)-1e-14<=z<=max(v)+1e-14

# Independent pairwise intersections of supporting lines.
poly = dict(duration_s=1,vertices=[[.8,.8],[1.2,.8],[1.2,1.2],[.8,1.2]])
bounds = [(0,.8,1.2),(1,.8,1.2),(.25,.94,.99),(.8,1.01,1.07)]
for t,a,b in bounds[2:]:
    poly = y._fit(poly,[.5,.5],dict(channel="R",time_s=t,limits=[a/2,b/2]))
pts = []
for (u,p),(v,q) in combinations([(t,z) for t,a,b in bounds for z in (a,b)],2):
    if u!=v:
        slope = (q-p)/(v-u)
        if all(a-1e-12<=p+(t-u)*slope<=b+1e-12 for t,a,b in bounds):
            pts.append((p-u*slope,slope))
for t in (0,.1,.37,.64,1):
    g = [a+t*b for a,b in pts]
    assert all(isclose(x,z) for x,z in zip(d.project(poly,dict(time_s=t)),[min(g),max(g)]))
assert y._fit(poly,[1,1],dict(channel="T",time_s=.5,limits=[.8,.81])) is None

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","drift_wafer"])
assert json.loads(job)==json.loads(json.dumps(workflow.example("drift_wafer")))
r = json.loads(subprocess.check_output(cli,input=job))["results"]
assert r["status"]=="outer_cover" and r["boxes"][0]["forecast"]["A"]["signal"]
design = r["history"][0]["design"]
assert design["selected"]=="standard" and design["worst"]==48
assert all(b["selected"]=="spectrumA" for b in design["branches"])
print(r["bounds"]["count"],r["history"][0]["design"],r["prediction_sha256"])

# Trim the experiment to check the two-stage interface without using any
# target to constrain the registration. These are simulated instrument rows.
request = json.loads(job)
args = request["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1),units=args["units"][:1],horizon=1)
for lot in args["lots"].values():
    lot["blind"] = [lot["blind"][0]]
    lot["candidates"] = []
audit = workflow.solve(**request)["results"]
args["expected_prediction"] = audit["prediction_sha256"]
from os_photonics.film_acquisition import _READINGS
args["blind_csv"] = _READINGS+"".join(f"\n{name},leak,R,101,0,100100,0,100,0" for name in ("A","B"))
scored = workflow.solve(**request)["results"]
assert scored["bounds"]==audit["bounds"] and scored["history"]==audit["history"]
assert all(b["blind"]["A"]["leak"]["status"]=="fail" for b in scored["boxes"])
args["drift"]["end_gain"][1] += .01
args["blind_csv"] = "invalid target"
try:
    workflow.solve(**request)
except ValueError as error:
    assert "frozen prediction changed" in str(error),error
else:
    raise AssertionError("changed training accepted")
