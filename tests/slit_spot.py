"""Finite split response against direct Gaussian quadrature."""
from math import exp
from os_photonics.slit_spot import calibrate


def port(v):
    return dict(count=round(1e12*v+100),dark=1000,duration_ratio=10,scale=[1e12]*2,
                matched=True,unsaturated=True,poisson=True,stable_dark=True)


def integral(start,stop,center):
    n = 2048
    dx = (stop-start)/n
    return dx/3*sum((1 if j in (0,n) else 4 if j%2 else 2)
                    *exp(-.5*(start+j*dx-center)**2) for j in range(n+1))


for extent in (.25,.8,2.,8.):
    for t in (-3.,-.35,0,.67,2.9):
        q = dict(left=port(integral(-extent,0,t)),right=port(integral(0,extent,t)),
                 sigma_deg=1,extent_deg=extent,transfer_deg=.1,prior_deg=3,risk=.001,matched=True)
        out = calibrate(**q)
        lo,hi = out["spot_deg"]
        assert lo<=t<=hi
        a,b = out["offset_deg"]
        assert a<=max(-3,t-.1)<=min(3,t+.1)<=b
assert calibrate(**dict(q,prior_deg=.1))["status"]=="incompatible"
assert calibrate(**dict(q,matched=False))["status"]=="unresolved"

from os_photonics.slit_spot import _mass,profile
for x,y in [(-2,-1),(-1,1),(.4,2),(1,2)]:
    bounds = _mass(x,y,-.5,.5,.6,1.6)
    for m in [-.5,0,.5]:
        for s in [.6,.8,1.,1.2,1.4,1.6]:
            p = integral(x/s,y/s,m/s)/(2*3.141592653589793)**.5
            assert bounds[0]-1e-12<=p<=bounds[1]+1e-12

edges = [-2,-1,0,1,2]
args = dict(edges_deg=edges,ports=[port(integral(a,b,.22)) for a,b in zip(edges,edges[1:])],
            width_deg=[.75,1.25],prior_deg=.3,risk=.001,matched=True,
            transfer_deg=.01,resolution_deg=.0001)
for budget in (1,50,8192):
    report = profile(**args,budget=budget)
    a,b = report["width_deg"]
    x,y = report["spot_deg"]
    assert a<=1<=b and x<=.22<=y
    if budget<8192:
        assert report["pending"]
assert b-a<.001 and y-x<.001 and not report["pending"]
assert profile(**dict(args,width_deg=[.8,.8]))["status"]=="incompatible"
assert profile(**args,split_only=True)["pending"]>0
