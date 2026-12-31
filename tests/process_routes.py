"""Offline cascade with a partially coherent launch and a rear-side return."""
from cmath import exp
import json
from math import pi
import subprocess
import sys
from os_photonics import process_film, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["job"]["layer_radius_nm"] = [0]
sample = dict(wavelength_nm=600,angle_deg=0)
ray = dict(sample,polarization="jones")
def plate(name,n):
    return dict(id=name,unit="A",method="taylor",axes=[0,None],stack=dict(
        substrate_n=1,layers=[dict(n=n,bounds_nm=[78,82],thickness_nm=80),
                              dict(material_id="H",thickness_nm=150,bounds_nm=[150,150])]))
system = dict(id="fresh",source="synthetic",resolution_nm=1,layer_radius_nm=[.02],
    export_table=True,export_process_boxes=True,stacks=[plate("X",[2,.04]),plate("Y",[1.4,.08])],
    rows=[dict(id="T",device="X",quantity="T",limits_W=[0,.001],
               samples=[dict(sample,polarization="s",power_W=.001)])])
study["systems"] = [system]
films = [dict(device=d,samples=[sample],heat_basis=True) for d in "XY"]
bundle = process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
# H=2 is a half-wave layer, contributing a minus sign to transmission.
path = dict(power_W=.001,jones=[[.6,0],[0,0]],counter_jones=[[0,.8],[0,0]],coherence=[.3,.4],
    steps=[dict(channel="X.front.T",ray=ray),dict(channel="Y.rear.R",ray=ray,turn_deg=90),
           dict(channel="X.rear.T",ray=ray)])
out = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                 text=True,input=json.dumps(dict(bundle=bundle,paths=[path]))))
cell, = out["cells"]
print(cell)
row = dict(id="out",paths=[path],limits_W=[0,.001])
assert process_table.replay(bundle=bundle,rows=[row])["cells"][0]["channels"][0]["predicted_W"]==cell["outputs"][0]["range_W"]

def airy(n,d):
    q = exp(2j*pi*n*d/600)
    a = (1-n)/(1+n)
    r,t = a*(1-q*q)/(1-a*a*q*q),-(1-a*a)*q/(1-a*a*q*q)
    return r,t,1-abs(r)**2-abs(t)**2

for offset in [-.02,0,.02]:
    r,t,a = airy(2+.04j,80+offset)
    b,_,c = airy(1.4+.08j,80+offset)
    x,y,z = 0,0,0
    for sign,w in [(1,.75),(-1,.25)]:
        u,v = .6,sign*.8j*(.6+.8j)
        f,g = abs(r*u+t*v)**2,abs(t*u+r*v)**2
        x += .001*w*(1-f-g+g*abs(b)**2*a)
        y += .001*w*g*c
        z += .001*w*g*abs(b*t)**2
    for name,value in zip("XY",[x,y]):
        heat = cell["loads"][name]
        assert heat["layer_ranges_W"][1]==[0,0]
        lo,hi = heat["layer_ranges_W"][0]
        assert 0<lo<=value<=hi<.001
        if not offset:
            assert abs(value-heat["layer_W"][0])<1e-18
    output, = cell["outputs"]
    lo,hi = output["range_W"]
    assert 0<lo<=z<=hi
    if not offset:
        assert abs(z-output["power_W"])<1e-18
try:
    process_table.trace(bundle=bundle,paths=[dict(path,steps=[dict(path["steps"][0],ray=dict(ray,angle_deg=1))])])
except ValueError as exc:
    assert "missing sampled" in str(exc)
else:
    raise AssertionError("unknown heating silently omitted")
