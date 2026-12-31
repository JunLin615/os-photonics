"""Held exterior coefficients and a fresh multi-point complex-field comparison."""
from itertools import product
import json
from os_photonics import order_near as near, order_bank
from os_photonics.utilities import guide

job = guide("order_bank")["example"]
base = job["nodes"][0]
def bank(points):
    nodes = [dict(base,wavelength_nm=w,angle_deg=a,azimuth_deg=z) for w,a,z in points]
    return order_bank.solve(**dict(job,nodes=nodes,exterior_fields=True))

axes = ([600,610],[18,20],[30,32])
options = dict(knots_nm=axes[0],angles_deg=axes[1],azimuths_deg=axes[2],
               max_step_nm=10,max_step_deg=2,max_step_azimuth_deg=2,tolerance=.003)
data = bank([*product(*axes),(605,19,31)])
table = json.loads(json.dumps(near.reduce_grid(data,tolerance_xy=.01,**options)))
print(table["cells"])
assert table["status"]=="tested"
query = dict(wavelength_nm=607,angle_deg=18.4,azimuth_deg=31.7,side="T",
             ps_V_m=[[3,0],[0,4]],points_nm=[[0,0,0],[33,80,50],[400,10,300]],
             tolerance_V_m=1,tolerance_A_m=.01)
fresh = bank([(607,18.4,31.7)])
for side in ("T","R"):
    query.update(side=side)
    got = near.read_grid(table,**query)
    actual = near.read(fresh,**query)
    assert got["method"]=="interpolated"
    for name,tol in (("E_V_m",.03),("H_A_m",.0001)):
        err = max(abs(complex(*a)-complex(*b)) for x,y in zip(got["samples"],actual["samples"])
                  for a,b in zip(x[name],y[name]))
        print(side,name,err)
        assert err<tol
assert near.read_grid(table,**dict(query,wavelength_nm=620))["status"]=="outside"
assert near.read_grid(table,**dict(query,tolerance_V_m=0))["status"]=="unresolved"
strict = near.reduce_grid(data,tolerance_xy=0,**options)
assert near.read_grid(strict,**query)["samples"]==[]
exact = dict(query,wavelength_nm=600,angle_deg=18,azimuth_deg=30)
assert near.read_grid(strict,**exact)["samples"]==near.read(data,**exact)["samples"]

beam = {k:query[k] for k in ("ps_V_m","angle_deg","azimuth_deg")}
args = dict(wavelength_nm=607,side="R",samples_per_axis=3,tolerance_V_m=1,
            tolerance_A_m=.01,tolerance_W=1e-16,
            pixels=[dict(center_nm=[100,20,15],size_nm=[90,70])])
single = near.receive(table,beams=[beam],**args)
double = near.receive(table,beams=[beam,beam],**args)
print(single["pixels"])
assert single["status"]=="within_tolerance"
assert double["pixels"][0]["signed_W"]==4*single["pixels"][0]["signed_W"]
off = dict(beam,ps_V_m=[[-3,0],[0,-4]])
assert near.receive(table,beams=[beam,off],**args)["pixels"][0]["signed_W"]==0
assert near.receive(strict,beams=[beam],**args)["pixels"] is None
assert near.receive(table,beams=[beam],**dict(args,tolerance_W=0))["status"]=="unresolved"
# One period at fine sampling integrates all off-diagonal terms to zero.
from math import cos, radians, isclose
for side in ("T","R"):
    got = near.receive(table,beams=[dict(beam,angle_deg=18,azimuth_deg=30)],
        **dict(args,side=side,wavelength_nm=600,samples_per_axis=4,
               pixels=[dict(center_nm=[0,0,5],size_nm=[500,435])]))
    power = sum(abs(sum(complex(*a)*complex(*b) for a,b in zip(r,beam["ps_V_m"])))**2
                for o in data["nodes"][0]["orders"] if o["side"]==side for r in o["jones"])
    expected = power*cos(radians(18))/(2*376.730313)*500*435*1e-18
    assert isclose(got["pixels"][0]["signed_W"],expected,rel_tol=1e-12)
