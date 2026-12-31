"""Exact plane-wave fringe and periodic-cell orthogonality."""
import math
import json
import subprocess
import sys
from tempfile import NamedTemporaryFile
from os_photonics import order_bank, order_spectrum, order_pixels
from os_photonics.utilities import guide

def build(job,angles):
    base = job["nodes"][0]
    job = dict(job,nodes=[dict(base,wavelength_nm=w,angle_deg=a) for w in (600,610) for a in angles]
               +[dict(base,wavelength_nm=605,angle_deg=sum(angles)/2)])
    return order_spectrum.reduce_grid(order_bank.solve(**job),knots_nm=[600,610],angles_deg=angles,
                                      max_step_nm=10,max_step_deg=50,tolerance=.01)

job = guide("order_bank")["example"]
empty = dict(job,solver="rcwa",geometry=dict(period_nm=300,layers=[
    dict(thickness_nm=80,segments=[[300,"a"]])]),nodes=[dict(materials=dict(a=1))])
table = build(empty,[-20,20])
beams = [dict(angle_deg=a,azimuth_deg=0,ps_sqrt_W_m2=[[0,0],y])
         for a,y in [(-20,[1000,0]),(20,[0,1000])]]
pixel = dict(center_nm=[120,0,1000],size_nm=[300,400],u=[1,0,0],v=[0,1,0])
args = dict(side="T",wavelength_nm=600,beams=beams,pixels=[pixel])
r = order_pixels.read(table,**args)["pixels"][0]
q = 4*math.pi*math.sin(math.radians(20))/600
expected = 2e6*300*400*1e-18*(1-math.sin(q*120)*math.sin(q*150)/(q*150))
print(r,expected)
assert math.isclose(r["signed_W"],expected,rel_tol=1e-12)
assert order_pixels.read(table,**dict(args,wavelength_nm=599))["pixels"] is None
beams[1]["angle_deg"] = -20
beams[1]["ps_sqrt_W_m2"][1] = [-1000,0]
assert abs(order_pixels.read(table,**args)["pixels"][0]["signed_W"])<1e-20

table = build(job,[18,20])
beams = [dict(angle_deg=19.3,azimuth_deg=31,ps_sqrt_W_m2=[[600,0],[0,800]])]
meter = order_spectrum.receive_grid(table,lines=[dict(angle_deg=19.3,azimuth_deg=31,
    wavelength_nm=607,jones=[[.6,0],[0,.8]],power_W=500*435*1e-12)],axis=[0,0,1],half_angle_deg=90)
for side,d in [("R",-1),("T",1)]:
    window = dict(pixel,size_nm=[500,435],center_nm=[51,34,d*800],v=[0,d,0])
    inputs = dict(side=side,wavelength_nm=607,beams=beams,pixels=[window])
    with NamedTemporaryFile("w") as f:
        json.dump(table,f)
        f.flush()
        result = json.loads(subprocess.check_output([sys.executable,"-I","-m",
            "os_photonics.order_pixels",f.name],input=json.dumps(inputs),text=True))
    r = result["pixels"][0]
    print(side,r)
    assert math.isclose(r["signed_W"],meter[side+"_W"],rel_tol=1e-12)
    assert abs(r["interference_W"])<1e-20
