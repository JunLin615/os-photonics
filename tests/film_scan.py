"""Synthetic trajectories, overlapping shifts and locked partial amendments."""
from cmath import exp
from copy import deepcopy
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path
from subprocess import run, check_output
import sys
from tempfile import TemporaryDirectory

from os_photonics import film_frozen as f, film_surface as s, film_yield as model, workflow
from os_photonics.film_acquisition import _READINGS


def reject(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("invalid amendment or trajectory")


spec = dict(range_nm=[500,600],duration_s=10,controls=[[[1,1],[1,1]],[[1,1],[2,2]]],
            reference=dict(id="common",offset_knots=[[0,0,0],[5,.05,.05],[10,0,0]]))
gain = s.register(dict(X=spec))
scan = dict(channel="R",instrument="X",range_nm=[505,595],duration_s=4,integrate_gain=True,
            scan_halfwidth_nm=.01,scan=[[0,510,0],[2,590,2],[4,550,1]],time_s=6)
pred = dict(segments=[[.2,.2],[.6,.6]])
# Rate*gain is cubic in each second. Integrate with independent Simpson rule.
for end in range(4,11):
    row = dict(scan,time_s=end)
    def integrand(u):
        t = end-4+u
        x = .1+.4*u if u<=2 else .9-.2*(u-2)
        rate = u if u<=2 else 3-u/2
        return rate*(1+t*x/10+.01*min(t,10-t))
    values = [(integrand(t)+4*integrand(t+.5)+integrand(t+1))/6 for t in range(4)]
    exact = (.2*sum(values[:2])+.6*sum(values[2:]))/5
    assert abs(s.project(gain,row)[0]-sum(values)/5)<1e-13
    assert abs(model._scale(row,pred,gain)[0]-exact)<1e-13
    assert model._fit(gain,pred,dict(row,limits=[exact-1e-8,exact+1e-8]))
    assert model._fit(gain,pred,dict(row,limits=[exact+.001,1])) is None
    assert model._fit(gain,pred,dict(row,limits=[0,exact-.001])) is None
for edits in [dict(scan=[[0,510,0],[4,570,0]]),dict(scan=[[0,510,1],[4,590,-1]]),
              dict(duration_s=5),dict(integrate_gain=False),dict(range_nm=[520,595])]:
    reject(lambda:s.project(gain,dict(scan,**edits)))
print("7 joint gain and optical integrals matched Simpson")

meters = s.register({k:dict(range_nm=[500,600],duration_s=10,
                            controls=[[[1,1]],[[1.1,1.1]]]) for k in "XYZ"})
q = dict(channel="R",range_nm=[505,595],duration_s=2,role="witness",cost=1,halfwidth=.001)
quotes = [dict(q,id="X",instrument="X",time_s=3,operator="b"),
          dict(q,id="Y",instrument="Y",time_s=6,duration_s=4,skills=["Y"],resources=["tile"]),
          dict(q,id="Z",instrument="Z",time_s=8,skills=["Z"],resources=["tile"],
               integrate_gain=True,scan_halfwidth_nm=.01,scan=[[0,510,0],[2,550,1]])]
lot = dict(candidates=quotes,blind=[dict(quotes[2],id="target",role="blind",time_s=10)])
schedule = dict(start_s=0,deadline_s=10,parallel=2,flexible=True,handover_s=1,
    stations=dict(bench=dict(instruments=["X","Z"],active="X",switch_cost=1,switch_s=.5)),
    shifts=[dict(slot_s=[0,4],operators=2,staff=dict(a=["Y"],b=["Y"])),
            dict(slot_s=[4,10],operators=2,staff=dict(b=["Y"],c=["Z"]))])
study = dict(lots=dict(L=lot),units=[dict(id=k,weight=1) for k in "XYZ"],
             budget=4,missing=0,reading_cells=10,horizon=3,schedule=schedule)
boxes = [dict(gain=meters,targets=dict(L=dict(target=dict(segments=[[.5,.5]]))),
              decisions=["pass" if v==.2 else "fail" for v in (x,y,z)],
              current_A=[[v,v] for v in (x,y,z)],
              unscaled=dict(X=[x,x],Y=[y,y],Z=dict(segments=[[z,z]])))
         for x,y,z in product((.2,.8),repeat=3)]


def freeze(case):
    return json.loads(json.dumps(f.freeze(case,deepcopy(boxes))))


def meta(a):
    return dict(archive=a,expected_prediction=a["prediction_sha256"],source="synthetic",permission="public")


first = freeze(study)
plan = first["packet"]["design"]
assert plan["selected"]==["X","Y","Z"] and plan["cost"]==4
join = next(p for p in plan["staffing"] if p["slot_s"]==[3,4])
assert {(e["operator"],e.get("handover",False)) for e in join["assignments"]}=={("a",False),("b",True)}
bad = deepcopy(study)
bad["schedule"]["handover_s"] = 1.01
assert len(freeze(bad)["packet"]["design"]["selected"])==2
rx = _READINGS+"\nL,X,R,20.6,.01,100,0,0,0"
reject(lambda:f.update(**meta(first),receipt_csv=rx,resolved_s=2.99))
partial = f.update(**meta(first),receipt_csv=rx,resolved_s=3.25)
saved = json.dumps(partial)
for times,now in [(dict(X=9),3.5),(dict(Y=9),3.5),(dict(Z=9),3.1),
                  (dict(Z=7),3.5),(dict(Z=9),5.75),(dict(target=9),3.5)]:
    reject(lambda:f.amend(**meta(partial),times_s=times,now_s=now))
amended = f.amend(**meta(partial),times_s=dict(Z=9),now_s=3.5)
assert json.dumps(partial)==saved
p = amended["packet"]
new = p["reservation"]["plan"]
assert new["slots_s"]==dict(X=[1,3],Y=[2,6],Z=[7,9])
assert join in new["staffing"] and new["switches"][0]["slot_s"]==[6.5,7]
assert p["remaining"]==0 and p["design"]["selected"]==["Y","Z"]
assert p["boxes"][0]["offers"]["Z"][0]>partial["packet"]["boxes"][0]["offers"]["Z"][0]
assert f.amend(**meta(first),times_s=dict(Z=9),now_s=3.5)["packet"]["remaining"]==0
reject(lambda:f.check(**meta(amended),blind_csv="unopened"))
reject(lambda:f.update(**meta(amended),receipt_csv=rx))
ry = _READINGS+"\nL,Y,R,21.2,.01,100,0,0,0"
rz = _READINGS+"\nL,Z,R,86.66666667,.01,100,0,0,0"
last = f.update(**meta(f.update(**meta(amended),receipt_csv=ry)),receipt_csv=rz)
assert last["packet"]["bounds"]["count"]==[2,2] and last["packet"]["remaining"]==0
target = _READINGS+"\nL,target,R,54.66666667,.01,100,0,0,0"
assert f.check(**meta(last),blind_csv=target)["results"][0]["joint"]=="not_excluded"
with TemporaryDirectory() as tmp:
    file,csv = Path(tmp)/"a.json",Path(tmp)/"r.csv"
    reader = Path(__file__).resolve().parents[1]/"examples"/"read_wafer.py"
    for archive,stage,text in [(amended,"receipt",rz),(last,"blind",target)]:
        file.write_text(json.dumps(archive))
        csv.write_text(text)
        args = [sys.executable,"-IS",reader,file,archive["prediction_sha256"],stage,csv]
        assert json.loads(check_output(args))["marginal_overlap"]
        if archive==amended:
            args[-2:] = ["blind",Path(tmp)/"not_opened"]
            assert b"pending receipts" in run(args,capture_output=True).stderr
print("1 s handover and partial reservation",new["slots_s"],last["packet"]["bounds"]["count"])

# Installed optical path. A separate single-film Airy integral over a scanned standard.
job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(width_nm=[20,20],divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
args["schedule"].update(parallel=2)
for name,l in args["lots"].items():
    l["blind"] = l["blind"][:1]
    l["candidates"] = [dict(l["training"][0],id=name,cost=1,halfwidth=.01,time_s=6,duration_s=4,
        integrate_gain=True,scan_halfwidth_nm=.001,range_nm=[530,534],scan=[[0,531,0],[2,532,1],[4,533,2]])]
    l["training"][0].update(time_s=1,duration_s=1,integrate_gain=True,
        scan_halfwidth_nm=.0005,scan=[[0,532,1],[1,532,2]])
    l["blind"][0].update(duration_s=2,integrate_gain=True,scan_halfwidth_nm=.0005,
        scan=[[0,532,2],[2,532,1]])
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
packet = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]["packet"]
assert packet["schema"]=="wafer-campaign/5" and packet["boxes"]


def airy(w):
    a,b,c = [sqrt(n*n-.5) for n in (1,2,1.5)]
    x,y = (a-b)/(a+b),(b-c)/(b+c)
    z = y*exp(4j*pi*b*900/w)
    return abs((x+z)/(1+x*z))**2


def signal(t):
    return sum(airy(531+t/2+d)*weight for d,weight in [(-20,.25),(0,.5),(20,.25)])


ts = [(i+.5)/1000 for i in range(4000)]
value = sum(t*signal(t) for t in ts)/sum(ts)
for b in packet["boxes"]:
    for name,l in args["lots"].items():
        limits = model._scale(l["candidates"][0],b["unscaled"][name],b["gain"])
        assert limits[0]<=value<=limits[1]
print("independent Airy weighted integral",value,limits)
