"""Synthetic shift scheduling, changing standards and independent frozen targets."""
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import check_output
import sys

from os_photonics import film_frozen as f, film_surface as s, workflow
from os_photonics.film_acquisition import _READINGS


def reject(action):
    try:
        action()
    except ValueError:
        return
    raise AssertionError("accepted invalid transaction")


ref = dict(id="drift",offset_knots=[[0,0,0],[4,-.1,.1],[8,0,0]])
spec = dict(range_nm=[500,600],duration_s=10,controls=[[[1,1]]],reference=ref)
gain = s.register(dict(X=spec,Y=spec,Z=spec))
r = dict(channel="R",range_nm=[540,541],instrument="X",time_s=2)
conditioned = s.constrain(gain,r,[1.02,1.03])
# A triangular additive error rises from zero to [.04,.06] and falls to zero.
for t in range(9):
    lo,hi = s.project(conditioned,dict(r,instrument="Y",time_s=t))
    assert abs(lo-1-.01*min(t,8-t))<1e-12 and abs(hi-1-.015*min(t,8-t))<1e-12
reject(lambda: s.project(gain,dict(r,time_s=9)))
for bad in ([[0,0,0],[0,0,0]],[[0,-1,0],[4,0,0]],[[0,0,0],[5,0,0],[8,0,0]]):
    reject(lambda: s.register(dict(X=spec,Y=dict(spec,reference=dict(ref,offset_knots=bad)))))

# Four synthetic process cells. The two fitted gains independently identify
# one binary product each. All standard samples have known reflectance .5.
quotes = [dict(r,id=k,instrument=k[0],booking=k[0],role="standard",standard_id=k[0],
               cost=1,refund=1,time_s=t,duration_s=d,halfwidth=.005)
          for k,t,d in [("Y1",3,1),("Y2",7,1),("Z1",2,1),("Z2",7,1),("Zgap",6,3)]]
study = dict(lots=dict(L=dict(candidates=quotes,blind=[dict(r,id="target",role="blind",time_s=4)])),
             units=[dict(id=k,weight=1) for k in "YZ"],budget=3,missing=0,horizon=2,reading_cells=10,
             schedule=dict(start_s=0,deadline_s=8,parallel=2,
                stations=dict(bench=dict(instruments=["X","Y"],active="X",
                                         switch_s=1,switch_cost=1,manual=True)),
                shifts=[dict(slot_s=[0,4],operators=2),dict(slot_s=[5,8],operators=2)],
                standards={k:dict(valid_s=[0,8]) for k in "YZ"}))
boxes = []
for y,z in product((.5,1.5),repeat=2):
    state = s.register({k:dict(spec,controls=[[[v,v]]]) for k,v in zip("XYZ",(1,y,z))})
    boxes.append(dict(gain=state,targets=dict(L=dict(target=[.5,.5])),
        decisions=["pass" if v<1 else "fail" for v in (y,z)],
        current_A=[[y,y],[z,z]],unscaled={q["id"]:[.5,.5] for q in quotes}))


def freeze(case):
    return json.loads(json.dumps(f.freeze(case,deepcopy(boxes))))


# Independent one-second occupancy table, no planner helpers or bin logic.
# With one measurement the worst branch leaves a single discordant pair.
for staff,manual,shared,until in product((1,2),(False,True),(False,True),(3,8)):
    case = deepcopy(study)
    calendar = case["schedule"]
    calendar["shifts"][0]["operators"] = staff
    calendar["stations"]["bench"]["manual"] = manual
    for std in calendar["standards"].values():
        std["valid_s"][1] = until
    if shared:
        for q in case["lots"]["L"]["candidates"]:
            q["standard_id"] = "Y"
    best = (8,0,0,[])
    for y,z in product([None]+quotes[:2],[None]+quotes[2:]):
        rows = [q for q in (y,z) if q]
        if not rows or any(q["time_s"]>until for q in rows):
            continue
        valid = True
        for t,cap in enumerate([staff]*4+[0]+[2]*3):
            used = sum(t in range(q["time_s"]-q["duration_s"],q["time_s"]) for q in rows)
            switch = int(manual and y is not None and t==y["time_s"]-2)
            if used+switch>cap or shared and used>1:
                valid = False
        if valid:
            best = min(best,(2-len(rows),len(rows)+int(y is not None),
                        max(q["time_s"] for q in rows),sorted(q["id"] for q in rows)))
    d = freeze(case)["packet"]["design"]
    assert (d["worst"],d["cost"],d["end_s"],d["selected"])==best
    if until==3:
        assert d["invalid_standard_slots"]==["Y2","Z2","Zgap"]
print("16 independent shift enumerations matched")


def meta(a):
    return dict(archive=a,expected_prediction=a["prediction_sha256"],source="synthetic",permission="public")


a = freeze(study)
assert a["packet"]["design"]["selected"]==["Y1","Z1"]
b = f.update(**meta(a),missed=["Y1"])
reject(lambda: f.check(**meta(b),blind_csv="sealed"))
c = f.update(**meta(b),receipt_csv=_READINGS+"\nL,Z1,R,26.25,.25,100,0,0,0",resolved_s=4)
assert c["packet"]["design"]["selected"]==["Y2"] and c["packet"]["design"]["switches"]==[]
assert c["packet"]["bounds"]["count"]==[1,2]
# Z1 gain .525 +/-.005 at 2 s implies offset [.04,.06] at 4 s.
for box in c["packet"]["boxes"]:
    lo,hi = box["forecast"]["L"]["target"]
    assert abs(lo-.52)<1e-12 and abs(hi-.53)<1e-12
d = f.update(**meta(c),receipt_csv=_READINGS+"\nL,Y2,R,75.625,.125,100,0,0,0")
assert d["packet"]["bounds"]["count"]==[1,1]
before = json.dumps(d)
target = _READINGS+"\nL,target,R,50,.1,100,0,0,0"
reject(lambda: f.update(**meta(c),receipt_csv=target))
assert f.check(**meta(d),blind_csv=target)["results"][0]["joint"]=="excluded"
assert json.dumps(d)==before
assert d["packet"]["schema"]=="wafer-campaign/3"
with TemporaryDirectory() as tmp:
    pred,csv = Path(tmp)/"forecast.json",Path(tmp)/"target.csv"
    pred.write_text(before)
    csv.write_text(target)
    reader = Path(__file__).resolve().parents[1]/"examples"/"read_wafer.py"
    audit = json.loads(check_output([sys.executable,"-IS",reader,pred,d["prediction_sha256"],"blind",csv]))
    assert audit==dict(marginal_overlap=[],receipt_count_cover=None)
f.verify(d,d["prediction_sha256"])
print("miss, retry and sealed target",lo,hi,d["packet"]["bounds"]["count"])
for edit in [dict(id="target"),dict(standard_id="unknown")]:
    case = deepcopy(study)
    case["lots"]["L"]["candidates"][0].update(edit)
    reject(lambda: freeze(case))
case = deepcopy(study)
case["lots"]["L"]["training"] = [dict(quotes[0],id="prior",time_s=.5)]
reject(lambda: freeze(case))

job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
args["schedule"].update(parallel=2,shifts=[dict(slot_s=[0,60],operators=1)],
                        standards=dict(tile=dict(valid_s=[0,50])))
for lot in args["lots"].values():
    lot["blind"] = lot["blind"][:1]
    for row in lot["training"]+lot["candidates"]:
        if row["role"]=="standard":
            row["standard_id"] = "tile"
for meter in args["instruments"].values():
    meter["reference"] = dict(id="common",offset_knots=[[0,-.01,.01],[60,-.02,.02]])
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
p = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]["packet"]
assert p["boxes"][0]["gain"]["groups"]["common"]["times_s"]==[0,60]
print("installed optical packet",p["design"])
