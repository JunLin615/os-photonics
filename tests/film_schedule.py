"""Independent tensor polynomial, calibration and timed synthetic purchases."""
import json
import subprocess
import sys
from math import isclose
from os_photonics import film_tensor_map as tensor, film_drift, film_policy, film_yield, workflow
from os_photonics.film_acquisition import _READINGS


# A mixed quadratic with controls in row-major order.
lot = dict(axes=["x","y"],shape=[3,2],
           fields=[dict(H=[a,0,0,0]) for a in (1,3,2,1,5,4)])
assert tensor.axes(lot)==("x","y")
sub = tensor.restrict(lot,((.1,.9),(.2,.5)))
for i in range(11):
    x = .1+.08*i
    for j in range(11):
        y = .2+.03*j
        expected = (1-x)**2*(1+2*y)+2*x*(1-x)*(2-y)+x*x*(5-y)
        actual = tensor.restrict(dict(lot,fields=sub),((i/10,i/10),(j/10,j/10)))
        assert all(isclose(v["H"][0],expected) for v in actual)

state = dict(duration_s=10,vertices=[[1,2]],surface=dict(range_nm=[400,800],
    blend=[[0,0],[0,.5],[1,1]]))
for t in (0,.25,.5,1):
    for x in (0,.25,.8,1):
        w = 400+x*400
        row = dict(time_s=10*t,range_nm=[w,w])
        assert isclose(film_drift.project(state,row)[0],1+t*t+t*(1-t)*x)
try:
    tensor.blend(state,dict(time_s=1,range_nm=[790,801]))
except ValueError:
    pass
else:
    raise AssertionError("extrapolated wavelength")

# Only the pair can resolve the two alternatives using a single unknown gain.
boxes = [dict(gain=[.5,1.5],unscaled=dict(a=[.5,.5],b=[v,v])) for v in (.3,.5)]
def plan(start=0,deadline=4,budget=2,duration=2):
    quotes = {k:("L",dict(cost=1,halfwidth=.001,channel="R",time_s=t,duration_s=d))
              for k,t,d in [("a",2,2),("b",4,duration)]}
    return film_policy.calibrated([(0,1,1)],boxes,quotes,budget,2,12,film_yield._fit,
                                  dict(start_s=start,deadline_s=deadline))
assert plan()["slot_s"]==[0,2] and plan()["worst"]==0
for p in (plan(start=.1),plan(deadline=3),plan(budget=1),plan(duration=2.1)):
    assert p["selected"] is None and p["worst"]==1

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = json.loads(subprocess.check_output(cli+["--example","scheduled_wafer"]))
args = job["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
for lot in args["lots"].values():
    lot["blind"] = [lot["blind"][0]]
    lot["candidates"] = []
initial = json.loads(subprocess.check_output(cli,input=json.dumps(job).encode()))["results"]
args["expected_prediction"] = initial["prediction_sha256"]
args["blind_csv"] = _READINGS+"".join(f"\n{k},leak,R,101,0,100100,0,100,0" for k in ("A","B"))
scored = workflow.solve(**job)["results"]
assert scored["history"]==initial["history"] and scored["bounds"]==initial["bounds"]
assert scored["boxes"][0]["blind"]["A"]["leak"]["status"]=="fail"
assert scored["boxes"][0]["joint_holdout"]=="excluded"
args["schedule"]["start_s"] += .01
args["blind_csv"] = "not even a CSV"
try:
    workflow.solve(**job)
except ValueError as exc:
    assert "frozen prediction changed" in str(exc),exc
else:
    raise AssertionError("accepted changed registration")
print("tensor, gain surface, schedule and holdout passed")
