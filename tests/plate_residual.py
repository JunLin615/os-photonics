"""Independent recursive Fresnel reflection and withheld CSV substitution."""
from cmath import exp
from math import sin,radians,sqrt,pi,fsum
from itertools import product
from os_photonics.plate_residual import solve
from os_photonics.utilities import guide
from os_photonics.study import record,replay

job = guide("plate_residual")["example"]
saved = record(dict(utility="plate_residual",arguments=job),source="synthetic")
assert replay(saved,atol=0,rtol=0)["matches"]
row, = saved["result"]["comparisons"]
print(row)
assert row["status"]=="consistent" and row["effects"]["coherence+quadrature"]>.05
assert abs(fsum(row["effects"].values())+row["predictions"]["baseline"]-.21-row["residual"])<1e-14
moved, = solve(**dict(job,holdout_csv=job["holdout_csv"].replace(",21,",",30,")))["comparisons"]
assert moved["status"]=="outside" and moved["predictions"]==row["predictions"]


def airy(n,w,a,p):
    x = sin(radians(a))
    ns = [1,n,1.5,1]
    q = [sqrt(i*i-x*x) for i in ns]
    y = q if p=="s" else [i*i/h for i,h in zip(ns,q)]
    r = 0
    for i,d in [(2,12000),(1,75),(0,0)]:
        f = (y[i]-y[i+1])/(y[i]+y[i+1])
        r = exp(4j*pi*d*q[i]/w)*(f+r)/(1+f*r)
    return abs(r)**2


job["plate"]["coherence"] = 1
job.update(holdout_csv="wavelength,angle_deg,polarization,T,abs_error_T\n600,30,unpolarized,80,3\n")
item, = solve(**job)["comparisons"]
for i,n in enumerate((2,2.08)):
    for k,count in enumerate((1,4)):
        label = "+".join(["coherence"]+["quadrature"]*k+["material"]*i)
        points = product(range(count),range(count),"sp")
        expected = 1-fsum(airy(n,600+5*((a+.5)/count-.5),30+2*((b+.5)/count-.5),p)
                          for a,b,p in points)/(2*count**2)
        assert abs(item["predictions"][label]-expected)<1e-12
