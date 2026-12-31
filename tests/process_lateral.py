"""Patch diffusion and thermally coupled transmission against independent balances."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import process_feedback,process_table

case = runpy.run_path(str(Path(__file__).with_name("process_feedback.py")))
request = case["request"]
path = case["path"]
request["paths"] = [dict(path,steps=path["steps"][:1])]
request["rows"] = [dict(id="neighbor",paths=[dict(path,steps=path["steps"][1:])],limits_W=[0,.001])]
request["columns"]["X"]["rear_K_W"] = None
edge = dict(devices=["X","Y"],half_widths_m=[.5e-6,.5e-6],length_m=1e-4,contact_m2K_W=1e-8)
request["lateral"] = [edge]
out = process_feedback.solve(**request)
print(out["cells"][0]["diffusion"])
assert out["status"]=="enclosed"
report = out["cells"][0]
image = report["history"][-1]["image_K"]
lo,hi = out["receiver"]["cells"][0]["channels"][0]["predicted_W"]
assert process_table.replay(bundle=out["bundle"],rows=request["rows"])==out["receiver"]
assert image[2][0]>0
for d in [89.99,90,90.01]:
    T = np.zeros(4)
    for _ in range(30):
        tx,a = case["airy"](.04,T[0],d)
        ty,b = case["airy"](.08,T[2],d)
        # z edges and then lateral edges. Independent dense conductance matrix.
        thickness = d*(1+.0001*T[::2])
        half = 5*thickness
        resistances = [half[0]+2375,half[1]+2375,10.1e6/min(thickness),5.1e6/150]
        D = np.array([[1,-1,0,0],[0,0,1,-1],[1,0,-1,0],[0,1,0,-1]])
        M = D.T@(D/np.array(resistances)[:,None])
        M[3,3] += 1/10375
        T = np.linalg.solve(M,[.001*a,0,0,0])
    print(d,T,ty*.001)
    for value,(low,high) in zip(T,image):
        assert low<=value<=high
    for j,item in enumerate(report["diffusion"]["edges"]):
        flow = (T[j]-T[j+2])/resistances[2+j]
        gradient = (T[j+2]-T[j])/1e-6
        for key,value in (("flow_W",flow),("gradient_K_m",gradient)):
            low,high = item[key]
            assert low<=value<=high
    assert lo<=ty*.001<=hi
for change in [dict(max_star_updates=1),dict(lateral=[edge,edge]),
               dict(columns={n:dict(c,rear_K_W=None) for n,c in request["columns"].items()})]:
    try:
        process_feedback.solve(**dict(request,**change))
    except ValueError:
        continue
    raise AssertionError("expected invalid network or exhausted budget")
