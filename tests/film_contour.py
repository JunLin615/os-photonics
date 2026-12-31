"""Installed registered contour, independent quadrature and conditional acquisition."""
from cmath import exp
from math import isclose, pi, sin, sqrt
import json
import subprocess
import sys
from os_photonics import film_area, film_policy, workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","contour_yield"])
assert json.loads(job)==json.loads(json.dumps(workflow.example("contour_yield")))
r = json.loads(subprocess.check_output(cli,input=job))["results"]
assert [h["retained"] for h in r["history"]]==[192,24,3]
assert [h["design"]["selected"] for h in r["history"]]==["scanA","scanB",None]
assert r["bounds"]["count"]==[1,3]
c = r["bounds"]["coverage"]["C"]
assert isclose(c["area_mm2"],.0832) and isclose(c["uncovered_mm2"],.064)
assert isclose(c["uncovered_W"]["signal"],.000754)
assert isclose(c["uncovered_W"]["pump"],.001*16/19)
print(r["bounds"]["currents_A"])


def average(x0,t,wl,angle,density):
    q = [sqrt(n*n-sin(angle*pi/180)**2) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    total = flux = 0
    for i in range(32):
        for j in range(32):
            if i+j>47 or (4<=i<12 and 4<=j<12):
                continue
            weight = density[2*(j//16)+i//16]*(.5 if i+j==47 else 1.)
            x,y = x0+(i-15.5)*.01,5+(j-15.5)*.01
            f = 1+.002*x+.001*y+.00032*t*(x*x+y*y)
            z = 0j
            for k,d in reversed(list(enumerate([0,61.08*f,60.6*f,500,60.18*(f-.004*x)]))):
                a = (q[k]-q[k+1])/(q[k]+q[k+1])
                z = (a+z)/(1+a*z)*exp(4j*pi*q[k]*d/wl)
            flux += weight*abs(z)**2
            total += weight
    return flux/total


for b in r["boxes"]:
    assert b["decisions"]==["pass","fail","unresolved"]
    for k,x in zip("ABC",[15,15,13]):
        a,d = b["axes"]["B" if k=="B" else "A"]
        for t in (a,(a+d)/2,d):
            signal = .0005*(1-.7*average(x,t,600,45,[2,1,2,1])-.3*average(x,t,605,44,[1,3,1,3]))
            pump = .0005*average(x,t,532,45,[1,2,1,2])
            for name,value in zip(("signal","pump","balance"),(signal,pump,signal-pump)):
                lo,hi = b["products"][k]["metrics"][name]["prediction"]
                assert lo<=value<=hi

# With two purchases no fixed pair resolves all four pass/fail conflicts.
quotes = {k:("A",dict(cost=1,halfwidth=0)) for k in "abc"}
boxes = [dict(probes={k:[v,v] for k,v in zip("abc",vs)})
         for vs in [(0,0,0),(0,1,0),(1,0,1),(1,0,0)]]
pairs = [(a,b,1) for a in (0,2) for b in (1,3)]
assert film_area.portfolio(pairs,boxes,quotes,2,2)["separated_weight"]<4
plan = film_policy.conditional(pairs,boxes,quotes,2,2)
assert plan["selected"]=="a" and plan["worst"]==0
assert [b["selected"] for b in plan["branches"]]==["b","c"]
for _,q in quotes.values():
    q["halfwidth"] = .5
assert film_policy.conditional(pairs,boxes,quotes,2,2)["worst"]==4
