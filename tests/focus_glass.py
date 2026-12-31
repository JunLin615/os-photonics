"""Interface limits and continuation of a dipole into matched glass."""
from os_photonics import solve
from os_photonics.cubepolar import build,focus_near
from cmath import exp
from math import pi

pupil=dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15],
           vortex=1,profile_na=[[.8,0,1],[1,1,0],[1.4,2,-1]])
points=[[7,4,0],[7,4,-1e-7],[0,0,-60]]
support=dict(n=1.5,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,near_nm=points)
case=dict(task="array_patch",source="synthetic",periods=[1,1],indices=[[[1.4,.04]]],
          pixel_nm=30,support=support,export_models=True)
jones=[[.6,0],[0,.8]]
packet=build(case,wavelengths_nm=[532])
near=focus_near(packet,532,jones)
assert near["status"]=="computed",near
a,b,c=near["rows"]
for key in ("empty","total"):
    for i,(u,v) in enumerate(zip(a[key],b[key])):
        assert abs(complex(*u)-complex(*v)*(2.25 if i==2 else 1))<1e-8,(key,u,v)
for i in range(3):
    host=sum(complex(*a[key][i]) for key in ("direct","reflected"))
    glass=sum(complex(*b[key][i]) for key in ("ordinary","supercritical","evanescent"))
    assert abs(host-glass*(2.25 if i==2 else 1))<1e-9,(host,glass)
print(b)
matched=dict(support,n=1,glass_pupil=dict(source="synthetic",power_W=.001,na=.85))
r=solve(dict(case,support=matched,operation="finite",wavelength_nm=532))["result"]
near=r["finite"]["near"]
assert near["status"]=="computed",near
p=complex(*r["substrate_moments"][0]["moment_nm3"][0])
distance=90
t=2*pi*distance/532
expected=p*exp(1j*t)*(t*t-1+1j*t)/distance**3
value=complex(*near["rows"][2]["transmitted"][0])
print(value,expected)
assert abs(value-expected)<1e-11
