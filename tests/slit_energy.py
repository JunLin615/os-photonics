"""Sharp pulse residual, rank loss, inconsistent energy and unavailable monitor."""
from os_photonics.slit_energy import monitor,orthogonal
from os_photonics.slit_moments import solve
from os_photonics.utilities import guide

# One cell only. W = 1+i x has constant projection and residual norm²=1/3.
disks = [(1.,0.),(0.,0.),(1/3,0.)]
q = orthogonal([-1,1],[[0,1/3]],disks,[0,0],4/3)
assert q["rank"]==1 and abs(q["projected_min"]-1)<1e-14
assert abs(q["defect"][0]-1/3)<1e-14
# A field in the probe span has no residual. Use two unequal cells.
edges = [-1,-.5,1]
rows = [(-.75,7/12),(.25,.25)]
x,y = .25j,.75
disks = [(x+y,0.),(-.75*x+.25*y,0.),(7/12*x+.25*y,0.)]
q = orthogonal(edges,rows,disks,[0,0],1+1e-14)
assert q["rank"]==2 and 0<=q["residual_max"]<1e-13
assert orthogonal(edges,rows,disks,[0,0],.95)["status"]=="incompatible"

power = dict(count=10**6,dark=10,duration_ratio=1,scale=[10**6]*2,matched=True,
             unsaturated=True,poisson=True,stable_dark=True)
assert monitor(**dict(power,count=0,dark=1000),risk=.01)["status"]=="incompatible"
assert monitor(**dict(power,stable_dark=False),risk=.01)["status"]=="unresolved"
receiver = guide("slit_counts")["example"]
del receiver["alpha"]
bright = dict(reference=2,events_per_unit=10**12,saturated=False,
              counts=[[4500000000000,500000000000],[2500000000000]*2,
                      [500000000000,4500000000000],[2500000000000]*2])
case = dict(receiver=receiver,pilot=[bright]*3,alpha=.05,matched=True,drift=.01,
            masks=dict(edges=[-1,0,1],error=[0,0]))
assert solve(**case,power=dict(power,matched=False))["status"]=="unresolved"
assert solve(**case,power=power)["status"]=="incompatible"
