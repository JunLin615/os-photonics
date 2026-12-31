"""Installed, synthetic two-meter handoff with an unobserved appointment."""
from copy import deepcopy
import json
import subprocess
import sys

from os_photonics import film_frozen as f, film_surface as s, workflow
from os_photonics.film_acquisition import _READINGS

ref = dict(id="tile",offset=[-.1,.1])
spec = dict(range_nm=[500,600],duration_s=10,controls=[[[1,1]]],reference=ref)
gain = s.register(dict(X=spec,Y=dict(spec,controls=[[[.99,1.01]]]),Z={k:v for k,v in spec.items()
                                                                   if k!="reference"}))
q = dict(channel="R",plate="same",cost=2,duration_s=1,halfwidth=.01,range_nm=[540,541])
x = dict(q,id="x",instrument="X",time_s=1)
y = dict(q,id="y",instrument="Y",time_s=3,booking="B",refund=1)
retry = dict(y,id="retry",time_s=5)
lot = dict(candidates=[x,y,retry],blind=[dict(y,id="target",role="blind",time_s=6)])
station = dict(instruments=["X","Y"],active="X",switch_s=1,switch_cost=1)
study = dict(lots=dict(L=lot),units=[dict(id=k,weight=1) for k in "XY"],budget=6,
             missing=1,reading_cells=12,horizon=2,
             schedule=dict(start_s=0,deadline_s=5,parallel=2,stations=dict(bench=station)))
boxes = [dict(gain=gain,targets=dict(L=dict(target=[.5,.5])),
              decisions=["pass" if v==.2 else "fail" for v in (a,b)],
              current_A=[[a,a],[b,b]],unscaled=dict(x=[a,a],y=[b,b],retry=[b,b]))
         for a in (.2,.8) for b in (.2,.8)]

def freeze(case):
    return json.loads(json.dumps(f.freeze(case,deepcopy(boxes))))

def meta(a):
    return dict(archive=a,expected_prediction=a["prediction_sha256"],source="synthetic",permission="public")

def reject(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("bad registration or transaction accepted")

first = freeze(study)
design = first["packet"]["design"]
assert design["selected"]==["x","y"] and design["cost"]==5
assert design["switches"][0]["slot_s"]==[1,2]
for change in [dict(switch_s=4),dict(switch_cost=3)]:
    case = deepcopy(study)
    case["schedule"]["stations"]["bench"].update(change)
    assert len(freeze(case)["packet"]["design"]["selected"])==1
case = deepcopy(study)
del case["schedule"]["stations"]
case["lots"]["L"]["candidates"] = [x,dict(y,time_s=1)]
assert len(freeze(case)["packet"]["design"]["selected"])==1  # same witness
reject(lambda: s.register(dict(X=spec,Y=dict(spec,reference=dict(ref,offset=[0,.1])))))
case["lots"]["L"]["candidates"][1]["refund"] = 3
reject(lambda: freeze(case))

rx = _READINGS+"\nL,x,R,21,.1,100,0,0,0"
target = _READINGS+"\nL,target,R,48,.1,100,0,0,0"
miss = f.update(**meta(first),missed=["y"])
assert miss["packet"]["remaining"]==2 and miss["packet"]["bounds"]==first["packet"]["bounds"]
assert miss["packet"]["design"]==dict(selected=["x"],reserved=True)
reject(lambda: f.update(**meta(miss),missed=["y"]))
reject(lambda: f.update(**meta(first),missed=["x"],receipt_csv=rx))
reject(lambda: f.update(**meta(first),missed=["target"]))
reject(lambda: f.check(**meta(miss),blind_csv=target))
reject(lambda: f.update(**meta(miss),receipt_csv=rx,resolved_s=2))
assert not f.update(**meta(miss),receipt_csv=rx,resolved_s=4.5)["packet"]["design"]["selected"]
b = f.update(**meta(miss),receipt_csv=rx)
assert b["packet"]["boxes"]==f.update(**meta(first),missed=["y"],receipt_csv=rx)["packet"]["boxes"]
assert b["packet"]["design"]["selected"]==["retry"] and b["packet"]["design"]["switches"]==[]
assert b["packet"]["bounds"]["count"]==[1,3]
for box in b["packet"]["boxes"]:
    lo,hi = box["forecast"]["L"]["target"]
    # 20.9..21.1 counts for R=.2 gives delta=[.045,.055]. Y also has ±.01 local error.
    assert abs(lo-.5175)<1e-12 and abs(hi-.5325)<1e-12
    assert s.project(box["gain"],dict(y,instrument="Z"))==[1,1]
c = f.update(**meta(b),receipt_csv=_READINGS+"\nL,retry,R,84,.1,100,0,0,0")
assert c["packet"]["remaining"]==0 and c["packet"]["bounds"]["count"]==[1,2]
assert f.check(**meta(c),blind_csv=target)["results"][0]["joint"]=="excluded"
f.verify(first,first["prediction_sha256"])
print("counts", [a["packet"]["bounds"]["count"] for a in (first,miss,b,c)],"forecast",lo,hi)

job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
for meter in args["instruments"].values():
    meter["reference"] = ref
args["schedule"].update(parallel=2,stations=dict(bench=dict(station,instruments=["blue","red"],active="blue")))
for l in args["lots"].values():
    l["blind"] = l["blind"][:1]
    for candidate in l["candidates"]:
        candidate["refund"] = 1
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
packet = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))["results"]["packet"]
assert packet["boxes"][0]["gain"]["groups"]["tile"]["strips"]
print("installed film_yield",packet["design"])
