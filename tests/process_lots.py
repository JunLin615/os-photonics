"""Whole-lot exclusion, blind transfer and a conflicting shared instrument."""
import json
from math import pi, sin
import subprocess
import sys
from os_photonics.utilities import guide
from os_photonics.process_lots import solve

request = guide("process_lots")["example"]
report = solve(**request)
result = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.process_lots"],
                                 input=json.dumps(request),text=True)
assert json.loads(result)==report
assert report["retained"]==["2"] and report["status"]=="feasible"
assert report["models"][0]["holdouts"]==[]
hold, = report["models"][1]["holdouts"]
assert hold["blind"]["decision"]=="pass"
for k in range(101):
    d = 70+k*.1
    # Airy formula, n=2 in air
    t = 1/(1+9/16*sin(4*pi*d/600)**2)
    for name,p in [("system",t),("witness",1-t)]:
        lo,hi = hold["blind_fractions"][name]
        assert lo<=p<=hi

job,lots = request["job"],request["lots"]
lots[-1]["readings"]["witness"]["value"] = .18
changed = solve(**request)
assert changed["status"]=="excluded"
assert report["retained"]==changed["retained"]
assert report["models"][1]["training"]==changed["models"][1]["training"]
held, = changed["models"][1]["holdouts"]
assert held["blind_fractions"]==hold["blind_fractions"] and held["joint"]["status"]=="excluded"

# The common offset can match either reading alone but never both.
meter = dict(id="ccd",source="synthetic",dark_counts=[0,100],gain_counts=[1000,1000],
             references=[dict(power=0,counts=50,error_counts=50)])
def reading(count):
    return dict(instrument="ccd",counts=count,error_counts=2)

lots[-1].update(instruments=[meter])
for count in (380,440):
    lots[-1]["readings"]["witness"] = reading(count)
    assert solve(**request)["status"]=="feasible"
job["rows"].append(dict(job["rows"][0],id="repeat"))
for lot in lots:
    lot["readings"]["repeat"] = lot["readings"]["witness"]
lots[-1]["readings"]["repeat"] = reading(380)
assert solve(**request)["status"]=="excluded"
lots[-1]["readings"]["repeat"] = dict(reading(380),instrument="independent")
lots[-1]["instruments"].append(dict(meter,id="independent"))
assert solve(**request)["status"]=="feasible"
lots[-1]["id"] = lots[0]["id"]
try:
    solve(**request)
except ValueError:
    pass
else:
    raise AssertionError("duplicated lot in fit and holdout")
print(report["retained"],hold["blind_fractions"])
