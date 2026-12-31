"""Installed continuous inversion, independent film check and adaptive replay."""
import json
import subprocess
import sys
from math import sqrt,pi
from cmath import exp
from os_photonics import workflow, film_yield as fy

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cmd+["--example","lot_yield"])
result = json.loads(subprocess.check_output(cmd,input=job))["results"]
history = result["history"]
print(history,flush=True)
assert [h["design"]["selected"] for h in history]==["scanA","scanB",None]
assert [h["bounds"]["count"] for h in history]==[[0,3],[1,3],[1,2]]
assert result["bounds"]["fraction"]==[1/3,2/3]
assert all(not h.get("overrun") for h in history)
assert all(10<b["width_nm"][0]<=b["width_nm"][1]<30 and
           .98<b["gain"][0]<=1<=b["gain"][1]<1.02 for b in result["boxes"])

# Normalized s-admittance recursion, air on both sides of the finite plate.
def reflect(x,y,t):
    f = 1+.002*x+.001*y+.00032*t*(x*x+y*y)
    q = [sqrt(n*n-.5) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    z = 0j
    for i,d in reversed(list(enumerate([0,61.08*f,60.6*f,500,60.18*(f-.004*x)]))):
        r = (q[i]-q[i+1])/(q[i]+q[i+1])
        z = (r+z)/(1+r*z)*exp(4j*pi*q[i]*d/600)
    return abs(z)**2


for b in result["boxes"]:
    assert b["decisions"]==["pass","fail"]
    for name in ("A","B"):
        a,c = b["axes"][name]
        lo,hi = b["blind"][name]["ammeter"]["prediction"]
        for t in (a,(a+c)/2,c):
            assert lo<=.0005*(1-.75*reflect(15,5,t)-.25*reflect(5,0,t))<=hi
replay = json.loads(job)
args = replay["steps"][1]["arguments"]
args["blind_csv"] = args["blind_csv"].replace(".000464",".000001")
args["expected_registration"] = result["registration"]
changed = workflow.solve(**replay)["results"]
assert changed["history"]==history and changed["bounds"]==result["bounds"]
assert all(b["blind"]["A"]["ammeter"]["status"]=="fail" for b in changed["boxes"])
# Shared axis with reversed decisions forbids independent count extrema.
boxes = [dict(decisions=["pass","fail"],current_A=[[1,1],[0,0]],probes=dict(a=[0,0],b=[0,0])),
         dict(decisions=["fail","pass"],current_A=[[0,0],[1,1]],probes=dict(a=[1,1],b=[1,1]))]
assert fy._summary(boxes,args["units"],0)["count"]==[1,1]
assert fy._fit([.5,1.5],[.2,.3],dict(channel="R",limits=[.3,.4]))==[1,1.5]
assert fy._fit([.5,1.5],[0,0],dict(channel="R",limits=[.3,.4])) is None
