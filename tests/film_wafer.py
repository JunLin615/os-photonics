"""Installed CLI, independent polar quadrature and a gain-only first purchase."""
import json
import subprocess
import sys
from math import sin, cos, pi, isclose
from os_photonics import film_area, film_policy, film_profile, film_yield, workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = subprocess.check_output(cli+["--example","wafer"])
assert json.loads(job)==json.loads(json.dumps(workflow.example("wafer")))
result = json.loads(subprocess.check_output(cli,input=job))["results"]
assert [h["design"]["selected"] for h in result["history"]]==["scanA","scanB",None]
assert result["bounds"]["count"]==[1,3]
c = result["bounds"]["coverage"]["C"]
assert isclose(c["area_mm2"],pi*(.16*.14-.024*.02))
assert isclose(c["uncovered_mm2"],.75*pi*.16*.14)
assert result["bounds"]["ratios"]["A"]["rejection"][0]>1
print(result["bounds"]["ratios"],c["uncovered_W"])

# Two-point radial Gauss and independent periodic angular midpoints.
u = json.loads(job)["steps"][1]["arguments"]["units"][0]
for name,m in u["metrics"].items():
    for key,nodes in m["nodes_by_bin"].items():
        sums = [0.]*4
        for k,(cx,cy,rx,ry) in enumerate(u["ellipses_mm"]):
            for i in range(1024):
                angle = 2*pi*(i+.5)/1024
                for radius in [.5-.5/3**.5,.5+.5/3**.5]:
                    x,y = cx+radius*rx*cos(angle),cy+radius*ry*sin(angle)
                    col,row = int(x>0),int(y>0)
                    dx,dy = x/.16+1-col,y/.16+1-row
                    value = sum(wx*wy*nodes[(row+j)*3+col+h]
                                for j,wy in enumerate([1-dy,dy]) for h,wx in enumerate([1-dx,dx]))
                    sums[2*row+col] += (-1)**k*radius*rx*ry*value
        assert all(isclose(x/sum(sums),y,abs_tol=2e-6)
                   for x,y in zip(sums,c["bins"][name][key]["fractions"]))

# An off-axis chord clipping a unit circle.
a,x,y,z = film_profile.curved([[0,0,1,1]],[-1,1,.5,1])
assert isclose(a,pi/3-3**.5/4) and isclose(x,a/2) and isclose(z,y/2)
assert isclose(y,4*.75**1.5/3-a)
assert film_area.ratio(dict(a=[1,2],b=[0,1]),
                       dict(numerator="a",denominator="b",limits=[0,4]))["prediction"] is None

# Marginal intervals overlap on both probes. Only their ratio separates.
quotes = {k:("L",dict(cost=1,halfwidth=.001,channel="R")) for k in "ab"}
boxes = [dict(gain=[.5,1.5],unscaled=dict(a=[.5,.5],b=[v,v]),
              probes=dict(a=[.25,.75],b=[.5*v,1.5*v])) for v in (.3,.5)]
conflicts = [(0,1,1)]
assert film_policy.conditional(conflicts,boxes,quotes,2,2)["worst"]==1
p = film_policy.calibrated(conflicts,boxes,quotes,2,2,12,film_yield._fit)
assert p["selected"]=="a" and p["worst"]==0
assert all(c["selected"]=="b" and c["immediate"]==1 for c in p["branches"])
assert film_policy.calibrated(conflicts,boxes,quotes,1,2,12,film_yield._fit)["worst"]==1
