"""Synthetic instrument cases, detached marginal checking and purchases."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import check_output
import sys

from os_photonics import film_surface as surface, film_frozen as frozen, workflow
from os_photonics.film_acquisition import _READINGS

spec = dict(range_nm=[500,600],duration_s=1,controls=[[[.7,1.3]]*2]*2)
initial = surface.register(dict(A=spec,B=spec))
row = dict(time_s=.5,range_nm=[550,550],instrument="A")
state = surface.constrain(initial,row,[.99,1.01])
assert surface.project(state,row)==[.99,1.01]
assert surface.project(state,dict(row,instrument="B"))==[.7,1.3]
assert surface.project(initial,row)==[.7,1.3]
for bad in [dict(row,time_s=-1),dict(row,range_nm=[500,601]),dict(row,instrument="C")]:
    try:
        surface.project(state,bad)
    except ValueError:
        pass
    else:
        raise AssertionError(bad)

job = workflow.example("instrument_wafer")
args = job["steps"][1]["arguments"]
args.update(divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
for lot in args["lots"].values():
    lot["blind"] = lot["blind"][:1]
    lot["candidates"] = []
cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
forecast = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]
assert forecast["packet"]["boxes"]
meta = dict(source="synthetic counter",permission="public")
blind = _READINGS+"".join(f"\n{k},leak,R,101,0,100100,0,100,0" for k in ("A","B"))
digest = forecast["prediction_sha256"]
audit = frozen.check(archive=forecast,expected_prediction=digest,blind_csv=blind,**meta)
assert audit["results"][0]["joint"]=="excluded"
assert frozen.verify(forecast,digest)["boxes"]


def detached(archive,stage,text):
    with TemporaryDirectory() as d:
        f = Path(d)/"archive.json"
        f.write_text(json.dumps(archive))
        g = Path(d)/"readings.csv"
        g.write_text(text)
        return json.loads(check_output([sys.executable,"-IS",str(Path(__file__).resolve().parents[1]/
            "examples/read_wafer.py"),str(f),archive["prediction_sha256"],stage,str(g)]))


assert detached(forecast,"blind",blind)["marginal_overlap"]==[]
# Artificial two-cell cover with an early and a late alternative.
q = dict(row,channel="R",cost=1,duration_s=.25,booking="scan",halfwidth=.01)
study = dict(lots=dict(L=dict(candidates=[dict(q,id="late",time_s=1),dict(q,id="early")],blind=[])),
    units=[dict(id="part",weight=1)],budget=2,missing=1,reading_cells=8,horizon=2,
    schedule=dict(start_s=0,deadline_s=.75))
boxes = [dict(gain=initial,targets={},decisions=[decision],current_A=[[v,v]],
              unscaled=dict(early=[v,v],late=[v,v])) for decision,v in (("pass",.2),("fail",.8))]
first = frozen.freeze(study,boxes)
assert first["packet"]["design"]["selected"]=="early"
receipt = _READINGS+"\nL,early,R,20,.1,100,0,0,0"
result = detached(first,"receipt",receipt)
assert result==dict(marginal_overlap=[0],receipt_count_cover=[1,2])
def update(receipt):
    return frozen.update(archive=first,expected_prediction=first["prediction_sha256"],
                         receipt_csv=receipt,**meta)
second = update(receipt)["packet"]
assert second["bounds"]["count"]==[1,2] and not second["available"]
assert second["remaining"]==1 and second["history"][0]["raw"]==receipt
assert update(receipt.replace("20,.1","50,.1"))["packet"]["status"]=="inconsistent_training"
assert update(receipt.replace("20,.1","50,40"))["packet"]["history"][0]["overrun"]
first["packet"]["boxes"][0]["offer"][0]=0
try:
    update("malformed")
except ValueError as e:
    assert "unchanged" in str(e)
else:
    raise AssertionError("modified forecast accepted")
print("detached check, raw update, exclusion, booking and integrity passed")
