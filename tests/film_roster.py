"""Synthetic scan integration, exhaustive skill assignments and amended purchase."""
from copy import deepcopy
from itertools import permutations, product
import json
from pathlib import Path
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics import film_surface as s, film_frozen as f, workflow
from os_photonics.film_acquisition import _READINGS


def reject(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("invalid registration accepted")


ref = dict(id="shared",offset_knots=[[0,0,0],[4,0,.08],[8,0,0]])
spec = dict(range_nm=[500,600],duration_s=8,controls=[[[1,1]]],reference=ref)
r = dict(channel="R",range_nm=[540,541],instrument="X",time_s=4,duration_s=4,integrate_gain=True)
# Local polynomial 1+(t/8)^2. Independent exact-per-second Simpson rule.
curve = s.register(dict(X=dict(spec,controls=[[[1,1]],[[1,1]],[[2,2]]])))
for a,b in [(i,j) for j in range(1,9) for i in range(j)]:
    vals = s.project(curve,dict(r,time_s=b,duration_s=b-a))
    for slope,value in zip((0,.02),vals):
        def gain(t):
            return 1+(t/8)**2+slope*min(t,8-t)
        mean = sum((gain(t)+4*gain(t+.5)+gain(t+1))/6 for t in range(a,b))/(b-a)
        assert abs(mean-value)<1e-13
reject(lambda: s.project(curve,dict(r,duration_s=5)))
print("72 integrated gain endpoints matched Simpson rule")

meters = s.register({k:spec for k in "XYZ"})
quotes = [dict(r,id=k,instrument=k,skills=[k],role="witness",time_s=7,
               cost=1,halfwidth=.001) for k in "YZ"]
prior = dict(r,id="training",time_s=1,duration_s=1,role="standard",standard_id="tile",operator="a")
study = dict(lots=dict(L=dict(training=[prior],candidates=quotes,blind=[dict(r,id="target",role="blind")])),
             units=[dict(id=k,weight=1) for k in "YZ"],budget=3,missing=0,horizon=2,reading_cells=10,
             schedule=dict(start_s=2,deadline_s=8,parallel=2,audit_training=True,
                stations=dict(bench=dict(instruments=["X","Y"],initial="X",active="X",skills=["change"],
                                         switch_s=1,switch_cost=1,manual=True)),
                shifts=[dict(slot_s=[0,5],operators=2,staff=dict(a=["change","Y","Z"],b=["Y","change"])),
                        dict(slot_s=[5,8],operators=2,staff=dict(c=["Y","Z"],d=["Y"]))],
                standards=dict(tile=dict(valid_s=[0,8]))))
boxes = [dict(gain=meters,targets=dict(L=dict(target=[.5,.5])),
        decisions=["pass" if v<.5 else "fail" for v in (y,z)],
        current_A=[[y,y],[z,z]],unscaled=dict(Y=[y,y],Z=[z,z]))
         for y,z in product((.2,.8),repeat=2)]


def freeze(case):
    return json.loads(json.dumps(f.freeze(case,deepcopy(boxes))))


# Independently enumerate both workers for every simultaneous assignment.
for first,second in product(([],["Y"],["Z"],["Y","Z"]),repeat=2):
    case = deepcopy(study)
    shifts = case["schedule"]["shifts"]
    shifts[0]["staff"]["b"] = first
    shifts[1]["staff"]["d"] = second
    both = all(any(all(task in staff[p] for task,p in zip("YZ",order))
                   for order in permutations(staff)) for staff in [s["staff"] for s in shifts])
    plan = freeze(case)["packet"]["design"]
    assert plan["selected"]==(["Y","Z"] if both else ["Z"])
print("16 exhaustive skill pairings matched")
for edits in [dict(operator="a",instrument="Z",standard_id="other"),
              dict(operator="b",instrument="Z"),dict(operator="b",standard_id="other"),
              dict(operator="b",instrument="Y",standard_id="other")]:
    case = deepcopy(study)
    case["schedule"]["standards"]["other"] = dict(valid_s=[0,8])
    case["lots"]["L"]["training"].append(dict(prior,id="other",**edits))
    reject(lambda: freeze(case))


def meta(archive):
    return dict(archive=archive,expected_prediction=archive["prediction_sha256"],
                source="synthetic log",permission="public")


a = freeze(study)
assert a["packet"]["training_audit"]["staffing"][0]["assignments"][0]["operator"]=="a"
assert a["packet"]["schema"]=="wafer-campaign/4"
reject(lambda: f.rebook(**meta(a),times_s={"target":8},now_s=2))
reject(lambda: f.rebook(**meta(a),times_s={"Y":8},now_s=2.5))
# An amendment can become infeasible because changing meters competes
# with the Z scan. Both workers are present but only a has both skills.
case = deepcopy(study)
case["schedule"]["shifts"][0]["staff"]["b"] = ["Y"]
conflict = f.rebook(**meta(freeze(case)),times_s={"Y":8},now_s=2)
assert conflict["packet"]["design"]["selected"]==["Z"]
b = f.rebook(**meta(a),times_s={"Y":8},now_s=2)
assert a["packet"]["design"]["slots_s"]["Y"]==[3,7]
assert b["packet"]["design"]["slots_s"]["Y"]==[4,8]
assert b["packet"]["history"][0]["parent"]==a["prediction_sha256"]
assert b["packet"]["remaining"]==3
assert b["packet"]["boxes"][0]["offers"]["Y"][1]<a["packet"]["boxes"][0]["offers"]["Y"][1]
for slot in b["packet"]["design"]["staffing"]:
    if slot["slot_s"] in ([4,5],[5,7]):
        crew = {job["task"]["id"]:job["operator"] for job in slot["assignments"]}
        assert crew==({"Y":"b","Z":"a"} if slot["slot_s"]==[4,5] else {"Y":"d","Z":"c"})
# True peak .06, Y mean .03, Z mean .04125, blind mean .03.
c = f.update(**meta(b),receipt_csv=_READINGS+"\nL,Y,R,20.6,.01,100,0,0,0")
reject(lambda: f.rebook(**meta(c),times_s={"Z":8},now_s=8))
reject(lambda: f.check(**meta(c),blind_csv="sealed"))
target = _READINGS+"\nL,target,R,51.5,.01,100,0,0,0"
reject(lambda: f.update(**meta(c),receipt_csv=target))
d = f.update(**meta(c),receipt_csv=_READINGS+"\nL,Z,R,83.3,.01,100,0,0,0")
assert d["packet"]["bounds"]["count"]==[1,1]
lo,hi = d["packet"]["boxes"][0]["forecast"]["L"]["target"]
assert .5149<lo<.515<hi<.5151
saved = json.dumps(d)
assert f.check(**meta(d),blind_csv=target)["results"][0]["joint"]=="not_excluded"
assert json.dumps(d)==saved
with TemporaryDirectory() as tmp:
    pred,csv = Path(tmp)/"forecast.json",Path(tmp)/"target.csv"
    pred.write_text(saved)
    csv.write_text(target)
    reader = Path(__file__).resolve().parents[1]/"examples"/"read_wafer.py"
    audit = json.loads(check_output([sys.executable,"-IS",reader,pred,d["prediction_sha256"],"blind",csv]))
    assert audit==dict(marginal_overlap=[0],receipt_count_cover=None)
print("off-shift handover, rebooking and detached blind forecast",lo,hi)

# Reduced installed optical registration with staggered synthetic scans.
job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
args["schedule"].update(parallel=2,audit_training=True,
    shifts=[dict(slot_s=[0,60],operators=2,staff=dict(a=["blue"],b=["red"]))])
for lot in args["lots"].values():
    lot["blind"] = lot["blind"][:1]
    for i,row in enumerate(lot["training"]):
        row.update(time_s=(i+1)/4,duration_s=.25)
    for row in lot["training"]+lot["candidates"]+lot["blind"]:
        if "instrument" in row:
            row.update(integrate_gain=True,duration_s=row.get("duration_s",2))
            if row["role"]!="blind":
                row["skills"] = [row["instrument"]]
for meter in args["instruments"].values():
    meter["reference"] = dict(id="common",offset_knots=[[0,-.01,.01],[.4,-.02,.02],[60,-.02,.02]])
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
archive = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]
assert len(archive["packet"]["training_audit"]["scans"])==8
moved = f.rebook(**meta(archive),times_s=dict(spectrumA=51),now_s=1)
assert moved["packet"]["boxes"] and moved["packet"]["schema"]=="wafer-campaign/4"
print("installed optical registration and audit",moved["packet"]["design"])
