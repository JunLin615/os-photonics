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

scan = "wavelength_bin,angle_bin,weight\r\n1,1,1\r\n0,1,0\r\n1,0,2\r\n0,0,7\r\n"
profile = dict(instrument="box",source="test scan",kind="synthetic",text=scan)
job.update(response=profile,batch_size=17,grids=[[1,1],[2,2]])
out = solve(**job)
item, = out["comparisons"]
assert out["response"]["shape"]==[2,2] and len(item["effects"])==15
pts = product(range(4),range(4),"sp")
def weighted(a,b,p):
    return (1-airy(2.08,600+5*((a+.5)/4-.5),30+2*((b+.5)/4-.5),p))*[[7,0],[2,1]][a//2][b//2]
expected = fsum(weighted(*point) for point in pts)/80
print(expected,item["effects"]["response"],item["effects"]["coherence+response"])
assert abs(expected-item["residual"]-.8)<1e-12
assert abs(expected-fsum(item["effects"].values())-item["predictions"]["baseline"])<1e-12
for invalid in [dict(profile,instrument="wrong"),dict(profile,text=scan.replace("1,1,1\r\n","")),
                dict(profile,text=scan+"1,1,1\n")]:
    try:
        solve(**dict(job,response=invalid))
    except ValueError:
        pass
    else:
        raise AssertionError(invalid)
