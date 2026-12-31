"""Installed area fixture, independent s-wave recursion and budget overlap."""
from cmath import exp
from math import sqrt, pi, isclose
import json
import subprocess
import sys
from os_photonics import film_area, workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","area_yield"])
assert json.loads(job)==json.loads(json.dumps(workflow.example("area_yield")))
result = json.loads(subprocess.check_output(cli,input=job))["results"]
h = result["history"]
print(h,flush=True)
assert [i["design"]["portfolio"] for i in h]==[["scanA","scanB"],["scanB"],[]]
assert [i["design"]["remaining"] for i in h]==[7,4,0]
assert result["bounds"]["missing"]==1
assert [i["bounds"]["count"] for i in h]==[[0,4],[1,4],[1,3]]
assert all(b["decisions"]==["pass","fail","unresolved"] for b in result["boxes"])
c = result["bounds"]["coverage"]["C"]
assert isclose(c["uncovered_mm2"],.0768)
assert isclose(c["uncovered_W"]["pump"],.001*5/6)
assert isclose(c["uncovered_W"]["signal"],.001*2/3)


def reflect(x,y,t,wl):
    f = 1+.002*x+.001*y+.00032*t*(x*x+y*y)
    q = [sqrt(n*n-.5) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    z = 0j
    for i,d in reversed(list(enumerate([0,61.08*f,60.6*f,500,60.18*(f-.004*x)]))):
        r = (q[i]-q[i+1])/(q[i]+q[i+1])
        z = (r+z)/(1+r*z)*exp(4j*pi*q[i]*d/wl)
    return abs(z)**2


for b in result["boxes"]:
    for u in json.loads(job)["steps"][1]["arguments"]["units"]:
        k = u["id"]
        x0 = 13 if k=="C" else 15
        a,d = b["axes"][u["lot"]]
        for name,m in u["metrics"].items():
            lo,hi = b["products"][k]["metrics"][name]["prediction"]
            for t in (a,(a+d)/2,d):
                # Integrate at a single color and angle inside the registered bin.
                # Also fill the unknown region with a plausible continuation.
                flux = 0
                for i in range(16):
                    for j in range(16):
                        w = m["density"][2*(j//8)+i//8]
                        r = reflect(x0+(i-7.5)*.02,5+(j-7.5)*.02,t,600 if name=="signal" else 532)
                        flux += w*(1-r if name=="signal" else r)
                assert lo<=.0005*flux/(64*sum(m["density"]))<=hi

# An expensive single probe resolves three of four conflicts. The two
# cheaper probes together separate all four under the same cost ceiling.
quotes = {k:("A",dict(cost=c,halfwidth=0)) for k,c in zip("abc",[4,2,2])}
boxes = [dict(probes=dict(a=[0,0],b=[0,0],c=[0,0]))]
for i in range(4):
    boxes.append(dict(probes={k:[int(v)]*2 for k,v in zip("abc",[i<3,i<2,i>=2])}))
conflicts = [(0,i,1) for i in range(1,5)]
assert film_area.portfolio(conflicts,boxes,quotes,4,1)["portfolio"]==["a"]
choice = film_area.portfolio(conflicts,boxes,quotes,4,2)
assert choice["portfolio"]==["b","c"] and choice["separated_weight"]==4
assert film_area.portfolio(conflicts,boxes,quotes,6,2)["cost"]==4
