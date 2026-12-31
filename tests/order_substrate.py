"""Dilute absorption on glass under oblique TE illumination, missing one tile."""
import math
import cmath
import json
from os_photonics import order_process

kappa = 1.e-5
line = dict(wavelength_nm=600,angle_deg=30,azimuth_deg=40,power_W=1.e-11,jones=[[0,0],[1,0]])
model = dict(solver="crossed",source="dilute on glass",harmonics=[1,2],tolerance=.01,
             nodes=[dict(wavelength_nm=600,angle_deg=30,azimuth_deg=40,substrate_n=1.5,
                         materials=dict(g=[1,kappa]))])
design = dict(period_nm=30,layers=[dict(thickness_nm=30,indices=[["g"]])])
receiver = dict(lines=[line],axis=[0,0,1],half_angle_deg=45)
report = order_process.solve(model=model,designs=dict(spot=design),scenarios=dict(nominal=[{}]),
                             min_width_nm=20,min_depth_nm=20,
                             requirements=[dict(receiver=receiver,lower_W=8e-12,upper_W=1e-11)])
job = dict(periods=[2,1],missing=[[0,0]],pixel_nm=30,lines=[line],tolerance_W=1.e-19,
           support=dict(panels=6,feedback_steps=24))
def read(**options):
    out = order_process.patch(report,**dict(job,**options))
    json.dumps(out,allow_nan=False)
    return out["designs"]["spot"]["nominal"]["lines"][0]
row = read()
print(row["status"],row.get("tile_layer_change_W"),row["periodic_W"])
w,v = math.sqrt(.75),math.sqrt(2)
r = (w-v)/(w+v)
q = 2*math.pi/600*w
factor = line["power_W"]*4*math.pi*kappa*30/600/w
for level,depths in zip(row["levels"],([15],[7.5,22.5])):
    expected = factor/2*sum(abs(1+r*cmath.exp(2j*q*d))**2 for d in depths)/len(depths)
    print(level["status"],level.get("finite",{}).get("absorption_W"),expected)
    assert level["interface_z_nm"]==30 and level["finite_model"]["substrate_n"]==1.5
    assert math.isclose(level["finite"]["absorption_W"],expected,rel_tol=1e-4)
assert row["status"]=="unresolved"
integral = factor*(1+r*r+2*r*math.sin(2*q*30)/(2*q*30))
assert math.isclose(row["periodic_W"][1],integral,rel_tol=1.e-4)
assert read(lines=[dict(line,power_W=1e-12)])["status"]=="within_tolerance"
assert read(periods=[4,1],missing=[[1,0],[2,0]])["reason"]=="interface_span"
