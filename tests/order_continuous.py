"""A uniform slab has an analytic power slope and non-monotone transmission."""
import math
import json
from os_photonics import order_process

receiver = dict(axis=[0,0,1],half_angle_deg=5,
                lines=[dict(wavelength_nm=600,angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])])
def design(width):
    return dict(period_nm=300,layers=[dict(thickness_nm=100,segments=[[width,"g"],[300-width,"g"]])])

# T=1/(1+F sin^2(phi)), |dT/dphi|<=F
f = 4*.04/(1-.04)**2
slope = .001*f*2*math.pi*1.5/600
def bound(scale):
    return [dict(source="analytic Airy + assumed solver allowance",error_W=1e-12,
                 slope_W=dict(etch=scale*slope*20,bias=scale*slope*10))]

job = dict(model=dict(source="synthetic glass",solver="rcwa",harmonics=[1,2],
                      tolerance=1e-7,nodes=[dict(wavelength_nm=600,angle_deg=0,materials=dict(g=1.5))]),
           requirements=[dict(receiver=receiver,lower_W=.0008,upper_W=.00094)],
           designs=dict(slab=design(150),thin=design(35),unknown=design(150),wrong=design(150)),
           min_width_nm=20,min_depth_nm=50,
           axes=dict(etch=[dict(depth_nm=20,edges_nm=[10])],bias=[dict(depth_nm=-10,edges_nm=[-8])]),
           steps=1,max_cases=36,envelopes=dict(slab=bound(1),wrong=bound(0)))
assert order_process.continuous(**dict(job,max_cases=35))["reason"]=="case_budget"
out = order_process.continuous(**job)
if out["status"]=="missing_dependency":
    raise SystemExit
json.dumps(out,allow_nan=False)
results = out["continuous"]
print(results)
assert out["shortlist"]==["slab"]
assert results["thin"]["violations"]==["-1,1"]
assert results["wrong"]["checks"][0]["reason"]=="inconsistent_envelope"
assert results["unknown"]["checks"][0]["reason"]=="missing_envelope"
check = results["slab"]["checks"][0]
low,high = check["covered_W"]
assert high-low>check["sampled_W"][1]-check["sampled_W"][0]
for i in range(601):
    phi = 2*math.pi*1.5*(70+i*.1)/600
    t = .001/(1+f*math.sin(phi)**2)
    assert low<=t<=high
    if i%100==0:
        assert any(abs(t-row["checks"][0]["fine"]["collected_W"])<1e-12
                   for row in out["records"]["slab"].values())
