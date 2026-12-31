"""Installed multi-slit optics and simultaneous frozen purchases."""
import json
import sys
from cmath import exp
from math import sqrt,pi
from subprocess import check_output
from copy import deepcopy

from os_photonics import film_frozen as f, workflow, film_surface
from os_photonics.film_acquisition import _READINGS

job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(width_nm=None,width_cells=1,divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
args["schedule"]["parallel"] = 2
for name,lot in args["lots"].items():
    lot["blind"] = lot["blind"][:1]
    lot["candidates"] = [dict(lot["training"][0],id="test"+name,cost=1,halfwidth=.01,
                              time_s=2,duration_s=1)]
for meter,width,shift in [("blue",19.95,-.01),("red",20.05,.01)]:
    args["instruments"][meter]["slit"] = dict(width_nm=[width,width],width_cells=1,
        offset_nm=[min(shift,0),max(shift,0)],offset_cells=2 if meter=="blue" else 1)
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
packet = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]["packet"]
assert packet["schema"]=="wafer-campaign/2" and packet["boxes"]

def reflect(wavelength):
    a,b,c = [sqrt(n*n-.5) for n in (1,2,1.5)]
    x,y = (a-b)/(a+b),(b-c)/(b+c)
    z = y*exp(4j*pi*b*900/wavelength)
    return abs((x+z)/(1+x*z))**2

for box in packet["boxes"]:
    for meter,name in [("blue","A"),("red","B")]:
        spec = box["slits"][meter]
        width = spec["width_nm"][0]
        a,b = box["unscaled"]["test"+name]
        for offset in spec["offset_nm"]:
            v = sum(w*reflect(532+offset+t) for t,w in [(-width,.25),(0,.5),(width,.25)])
            assert a<=v<=b
        print(meter,spec,a,b)

# A four-state registration with two independent binary settings.
spec = dict(range_nm=[500,600],duration_s=1,controls=[[[.9,1.1]]])
gain = film_surface.register(dict(X=spec,Y=spec))
q = dict(channel="R",cost=1,duration_s=.5,time_s=1,halfwidth=.01,range_nm=[540,541])
lot = dict(candidates=[dict(q,id=k,instrument=k) for k in "XY"],
           blind=[dict(q,id="target",instrument="X",role="blind")])
study = dict(lots=dict(L=lot),units=[dict(id=k,weight=1) for k in "XY"],budget=2,
    missing=0,reading_cells=8,horizon=2,schedule=dict(start_s=0,deadline_s=1,parallel=2))
boxes = [dict(gain=gain,targets=dict(L=dict(target=[.5,.5])),
              decisions=["pass" if v==.2 else "fail" for v in (x,y)],
              current_A=[[x,x],[y,y]],unscaled=dict(X=[x,x],Y=[y,y]))
         for x in (.2,.8) for y in (.2,.8)]
first = f.freeze(study,deepcopy(boxes))
assert first["packet"]["design"]["selected"]==["X","Y"]
assert first["packet"]["design"]["worst"]==0
for change in [dict(resources=["lamp"]),dict(booking="same"),dict(instrument="X")]:
    restricted = deepcopy(study)
    for r in restricted["lots"]["L"]["candidates"]:
        r.update(change)
    assert len(f.freeze(restricted,deepcopy(boxes))["packet"]["design"]["selected"])==1

def args_for(a):
    return dict(archive=a,expected_prediction=a["prediction_sha256"],source="synthetic",permission="public")

x,y,t = "\nL,X,R,20,.1,100,0,0,0","\nL,Y,R,80,.1,100,0,0,0","\nL,target,R,52,.1,100,0,0,0"
def receipt(a,text):
    return f.update(**args_for(a),receipt_csv=_READINGS+text)
partial = receipt(first,y)
assert partial["packet"]["remaining"]==0 and partial["packet"]["design"]["selected"]==["X"]
for invalid in [lambda: receipt(partial,y),lambda: receipt(partial,t),lambda: receipt(first,x+x),
                lambda: f.check(**args_for(partial),blind_csv=_READINGS+t)]:
    try:
        invalid()
    except ValueError:
        pass
    else:
        raise AssertionError("invalid observation accepted")
final = receipt(partial,x)
assert final["packet"]["boxes"]==receipt(first,x+y)["packet"]["boxes"]
assert final["packet"]["remaining"]==0 and final["packet"]["bounds"]["count"]==[1,1]
assert f.check(**args_for(final),blind_csv=_READINGS+t)["results"][0]["joint"]=="excluded"
f.verify(first,first["prediction_sha256"])
from tempfile import TemporaryDirectory
from pathlib import Path
with TemporaryDirectory() as tmp:
    a,b = Path(tmp)/"a.json",Path(tmp)/"b.csv"
    a.write_text(json.dumps(first))
    b.write_text(_READINGS+y)
    reader = Path(__file__).resolve().parents[1]/"examples"/"read_wafer.py"
    check = json.loads(check_output([sys.executable,"-IS",reader,a,first["prediction_sha256"],"receipt",b]))
    assert check["marginal_overlap"]==[1,3]
print("parallel",first["packet"]["design"],[len(a["packet"]["boxes"]) for a in (first,partial,final)])
