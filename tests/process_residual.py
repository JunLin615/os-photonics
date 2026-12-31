"""Propagate spatial balance defects to the neighboring probe decision."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import process_feedback

case = runpy.run_path(str(Path(__file__).with_name("process_lateral.py")))
request = case["request"]
lo,hi = case["lo"],case["hi"]
row, = request["rows"]
row["limits_W"] = [lo-1e-9,hi+1e-9]
assert process_feedback.solve(**request)["acceptance"]=="pass"
residual = [0,1e-5,0,0]
out = process_feedback.solve(**request,spatial_residual_W=residual)
assert out["acceptance"]=="unresolved"
report, = out["cells"]
diffusion = report["diffusion"]
assert diffusion["star_updates"]==2*case["report"]["diffusion"]["star_updates"]
err = diffusion["spatial_error_K"]
assert np.all(np.linalg.solve(case["M"],residual)<=err)
a,b = out["receiver"]["cells"][0]["channels"][0]["predicted_W"]
print("K",err,"W",lo,hi,a,b)
assert a<lo<hi<b
for sign in (-1,1):
    d = 90
    T = np.zeros(4)
    for _ in range(30):
        tx,loss = case["case"]["airy"](.04,T[0],d)
        ty,_ = case["case"]["airy"](.08,T[2],d)
        thickness = d*(1+.0001*T[::2])
        half = 5*thickness
        r = [half[0]+2375,half[1]+2375,10.1e6/min(thickness),5.1e6/150]
        D = case["D"]
        M = D.T@(D/np.array(r)[:,None])
        M[3,3] += 1/10375
        T = np.linalg.solve(M,[.001*loss,sign*1e-5,0,0])
    assert a<ty*.001<b
    for t,(u,v) in zip(T,report["history"][-1]["image_K"]):
        assert u<t<v
for bad in [dict(spatial_residual_W=[1]),dict(spatial_residual_W=[0,0,-1,0]),
            dict(max_star_updates=diffusion["star_updates"]-1),dict(lateral=None)]:
    try:
        process_feedback.solve(**dict(dict(request,spatial_residual_W=residual),**bad))
    except ValueError:
        continue
    raise AssertionError("expected invalid residual or exhausted budget")
