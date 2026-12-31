"""Outside-checkout replay, independent field and raw observation checks."""
from cmath import exp
from math import pi,sqrt
import json
import subprocess
import sys

from os_photonics import film_acquisition as raw,film_map

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","raw_lots"])))["results"]
assert len(out["before"])==4 and out["after"]==["linearradial"]
assert out["design"]["separated_count"]==[6,6] and not out["quote_overruns"]
assert out["design"]["best"]["selected"]==["scanA","scanB"]
print(out["design"]["best"])
assert film_map._extent(-2,1,0,2)==(-1,8)
assert raw._limits("R",40,1,100,2,10,2)==[27/90,33/90]


def reflection(x,y,r,w):
    a = 1+.002*x+.001*y+r*(x*x+y*y)
    q = [sqrt(n*n-.5) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    amp = 0j
    for j,d in reversed(list(enumerate([0,61.08*a,60.6*a,500,60.18*(a-.004*x)]))):
        f = (q[j]-q[j+1])/(q[j]+q[j+1])
        amp = (f+amp)/(1+f*amp)*exp(4j*pi*q[j]*d/w)
    return abs(amp)**2


for lot,r in [("A",0),("B",.0002)]:
    result = out["predictions"]["linearradial"][lot]
    assert result["training_resolved"]
    held = result["blind"]
    assert held["ammeter"]["design_status"]=="pass"
    assert all(v["status"]==("pass" if lot=="A" else "fail") for v in held.values())
    for u in [-.01,.003,.01]:
        def R(w):
            return .75*reflection(15+u,5-u,r,w)+.25*reflection(5+u,u,r,w)
        current = .0005*(1-R(600))
        lo,hi = held["ammeter"]["prediction"]
        assert lo<=current<=hi
        for name,w in [("leak",532),("signal",600)]:
            power = sum(weight*R(w+offset+.001) for offset,weight in
                        [(-20,.2499),(0,.5),(20,.2501)])
            for tail in (0.,1.):
                value = .99999*(power if name=="leak" else 1-power)+.00001*tail
                low,high = held[name]["prediction"]
                assert low<=value<=high
    print(lot,held["ammeter"])

args = raw.example(out["training"]["A"]["plan"])
plan = raw.solve(**dict(args,followup_csv=None,blind_csv=None,budget=4))
assert plan["design"]["best"]["selected"]==["scanA"]
assert plan["design"]["separated_count"]==[4,4]
changed = raw.solve(**dict(args,expected_registration=out["registration"],
                           blind_csv=args["blind_csv"].replace(".000464",".000458")))
assert changed["after"]==out["after"] and changed["design"]==out["design"]
assert changed["predictions"]["linearradial"]["B"]["blind"]["ammeter"]["status"]=="pass"
for invalid in [dict(expected_registration=plan["registration"]),dict(permission=""),
                dict(training_csv=args["training_csv"].replace("100100","100")),
                dict(sites_csv=args["sites_csv"].replace("edge,2","edge,1")),
                dict(followup_csv=args["followup_csv"].replace("scanA","scanB")),
                dict(blind_csv=args["blind_csv"].replace("ammeter","gauge"))]:
    try:
        raw.solve(**dict(args,**invalid))
    except ValueError:
        continue
    raise AssertionError(invalid)
