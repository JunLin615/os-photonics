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
