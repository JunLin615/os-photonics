"""Synthetic adaptive sweep, same-shift overlap, replacement and independent accounting."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
from subprocess import run, check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics import film_surface as s, film_frozen as f, film_yield as model, workflow
from os_photonics.film_acquisition import _READINGS


def reject(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("invalid reservation accepted")


meters = s.register({k:dict(range_nm=[500,600],duration_s=10,controls=[[[1,1]]]) for k in "XYZ"})
q = dict(channel="R",range_nm=[505,595],duration_s=2,role="witness",cost=1,halfwidth=.001)
scan = dict(q,instrument="X",time_s=3,integrate_gain=True,scan_halfwidth_nm=.001,
            scan=[[0,510,0],[1,530,1],[2,550,2]],refine=dict(power_span=.11,max_segments=6))
pred = s.adaptive_scan(scan,lambda band:[(v-500)/100 for v in band])
# P(t)=.1+.2t, weighted by t.
exact = .1+.2*4/3
lo,hi = model._scale(scan,pred,meters)
assert lo<exact<hi and hi-lo<.11 and len(pred["segments"])==4 and not pred["unresolved"]
assert model._fit(meters,pred,dict(scan,limits=[exact,exact]))
assert model._fit(meters,pred,dict(scan,limits=[0,lo-.001])) is None
reject(lambda:s.adaptive_scan(dict(scan,refine=dict(power_span=.1,max_segments=1)),lambda b:[0,1]))
print("analytic linear response",exact,[lo,hi])

quotes = [dict(q,id="X",instrument="X",time_s=3,operator="b"),
          dict(q,id="Y",instrument="Y",time_s=7,duration_s=5),
          dict(q,id="Z",instrument="Z",time_s=6,operator="a",booking="z"),
          dict(q,id="W",instrument="Z",time_s=7,operator="a",booking="z",cost=2,refund=1),
          dict(q,id="V",instrument="Z",time_s=8,operator="a",cost=3)]
lot = dict(candidates=quotes,blind=[dict(q,id="target",instrument="Z",role="blind",time_s=10)])
schedule = dict(start_s=0,deadline_s=10,parallel=2,flexible=True,handover_s=1,relay_s=[3.5,4],
    stations=dict(bench=dict(instruments=["X","Z"],active="X",switch_cost=1,switch_s=.5)),
    shifts=[dict(slot_s=[0,10],operators=2,staff=dict(a=[],b=[]))])
study = dict(lots=dict(L=lot),units=[dict(id=k,weight=1) for k in "XYZ"],
             budget=5,missing=0,reading_cells=10,horizon=3,schedule=schedule)
boxes = [dict(gain=meters,targets=dict(L=dict(target=[.5,.5])),
              decisions=["pass" if v==.2 else "fail" for v in (x,y,z)],
              current_A=[[v,v] for v in (x,y,z)],
              unscaled=dict(X=[x,x],Y=[y,y],Z=[z,z],W=[z,z],V=[z,z]))
         for x,y,z in product((.2,.8),repeat=3)]


def freeze(case):
    return json.loads(json.dumps(f.freeze(case,deepcopy(boxes))))


def meta(a):
    return dict(archive=a,expected_prediction=a["prediction_sha256"],source="synthetic",permission="public")


first = freeze(study)
plan = first["packet"]["design"]
assert plan["selected"]==["X","Y","Z"] and plan["cost"]==4
join = [p for p in plan["staffing"] if any(e.get("handover") for e in p["assignments"])]
assert sum(p["slot_s"][1]-p["slot_s"][0] for p in join)==1
for cuts in [[],[3.5]]:
    case = deepcopy(study)
    case["schedule"]["relay_s"] = cuts
    assert len(freeze(case)["packet"]["design"]["selected"])==2
rx = _READINGS+"\nL,X,R,20,.01,100,0,0,0"
partial = f.update(**meta(first),receipt_csv=rx)
saved = json.dumps(partial)
for old,new,t in [("X","W",3),("Y","W",3),("Z","W",3.6),("Z","target",3),("Z","V",3)]:
    reject(lambda:f.amend(**meta(partial),times_s={},now_s=t,replacements={old:new}))
amended = f.amend(**meta(partial),times_s={},now_s=3.25,replacements={"Z":"W"})
assert json.dumps(partial)==saved
p = amended["packet"]
assert p["remaining"]==0 and p["design"]["selected"]==["Y","W"] and p["available"]==["V"]
assert all(j in p["reservation"]["plan"]["staffing"] for j in join)
reject(lambda:f.check(**meta(amended),blind_csv="unopened"))
reject(lambda:f.update(**meta(amended),receipt_csv=rx.replace(",X,",",Z,")))
ry = rx.replace(",X,",",Y,")
last = f.update(**meta(amended),receipt_csv=ry,missed=["W"])
assert last["packet"]["remaining"]==1 and last["packet"]["bounds"]["count"]==[2,3]
target = _READINGS+"\nL,target,R,50,.01,100,0,0,0"
assert f.check(**meta(last),blind_csv=target)["results"][0]["joint"]=="not_excluded"
with TemporaryDirectory() as tmp:
    file,csv = Path(tmp)/"a.json",Path(tmp)/"r.csv"
    reader = Path(__file__).resolve().parents[1]/"examples"/"read_wafer.py"
    for archive,stage,text in [(amended,"receipt",ry),(last,"blind",target)]:
        file.write_text(json.dumps(archive))
        csv.write_text(text)
        args = [sys.executable,"-IS",reader,file,archive["prediction_sha256"],stage,csv]
        report = json.loads(check_output(args))
        assert report["marginal_overlap"] and report["verified_remaining"]==archive["packet"]["remaining"]
        if archive==amended:
            args[-2:] = ["blind",Path(tmp)/"not_opened"]
            assert b"pending receipts" in run(args,capture_output=True).stderr
print("same shift join, replacement and no-show",p["design"],last["packet"]["remaining"])

job = f.adaptive_example(workflow.example("swept_wafer"))
packet = workflow.solve(**job)["results"]["packet"]
assert packet["schema"]=="wafer-campaign/6"
row = job["steps"][1]["arguments"]["lots"]["A"]["candidates"][0]
box = packet["boxes"][0]
pred = box["unscaled"]["A"]
limits = model._scale(row,pred,box["gain"])
assert len(pred["segments"])==6 and pred["unresolved"]==[0,1]
assert limits[0]<=.25269461<=limits[1] and limits[1]-limits[0]<.048
print("Airy sweep",limits,pred["unresolved"])
