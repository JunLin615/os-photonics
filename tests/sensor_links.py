"""Synthetic lip. Compare independent square and triangular quadratures."""
from math import isclose
from os_photonics.camera_heat import return_surface
from os_photonics.aperture_path import solve
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
case.update(observations=None, modes=case["modes"][:1])
path = case["modes"][0]["path"]
path["frame"]["origin_nm"] = [-200,0,0]
path["plane"].update(dx_nm=400,ex=[[[1,0],[.5,.3]]],ey=[[[0,0],[0,0]]])
path["steps"] = path["steps"][-1:]
step = path["steps"][0]
step.update(frame=dict(path["frame"],origin_nm=[0,0,2000]),subcells=1)
step["detector"].update(save_subpixels=True)
fractions = dict(source="synthetic",kind="synthetic",
                 bands=[dict(wavelength_nm=500,absorptance=.8,heat_fraction=.25)])
nodes = [[x*1e-9,y*1e-9,z*1e-9] for x0,z in [(-100,2000),(300,1000)]
         for x,y in [(x0,-100),(x0+200,-100),(x0+200,100),(x0,100)]]
inputs = dict(conversion=dict(fractions,subpixels=True),nodes_m=nodes,mesh_frame="bench",
              displacement_m=[[0,0,0]]*4+[[-300e-9,0,0]]*4,
              triangles=[[0,1,2],[0,2,3],[4,5,6],[4,6,7]],
              tolerance_m=1e-12,shadow_clearance_m=1e-12,source="moving lip",
              blocker=dict(fractions,indices=[2,3],subdivisions=16))
out = return_surface(case,**inputs)
del inputs["blocker"]
spec = dict(source="synthetic",r=[.1,0],screens=[],max_sweeps=12,tolerance_V_m=1e-8)
occluded = return_surface(case,**inputs,reflectors=dict(green=spec))
assert occluded["returns"]["green"]["visibility"]["blocked"]>0
for a,b in zip(out["modes"][0]["signed_W"],occluded["modes"][0]["signed_W"]):
    assert isclose(a,b,rel_tol=1e-12)

from os_photonics.aperture_patches import solve as patches
def cell(x):
    f = dict(path["frame"],origin_nm=[x,0,2000],u=[.8,0,.6 if x<0 else -.6])
    return dict(screen=dict(frame=f,dx_nm=100,dy_nm=100,shape=[1,1],r=[.4,0],t=[0,0]),detector=None)
args = dict(source="synthetic",frame=path["frame"],plane=path["plane"],screens=[],probes=[],
            max_sweeps=12,tolerance_V_m=1e-10,sensor=[cell(-300),cell(300)])
mesh = dict(nodes_m=[[0,-1e-6,1.9e-6],[0,1e-6,1.9e-6],[0,0,2.1e-6]],triangles=[[0,1,2]],
            displacement_m=[[0,0,0]]*3,clearance_m=1e-12)
def watts(o):
    return o["sensor_incident"][0]["midpoint_W"]
open_result = patches(**args)
closed = patches(**args,sensor_mesh=mesh)
assert closed["sensor_links"]==[[1],[0]]
assert isclose(watts(open_result),watts(closed),rel_tol=1e-12)
mesh["displacement_m"] = [[0,3e-6,0]]*3
linked = patches(**args,sensor_mesh=mesh)
print(watts(closed),watts(linked),linked["residual_V_m"])
assert linked["status"]=="converged" and linked["visibility"]["blocked"]==0
assert not isclose(watts(linked),watts(closed),rel_tol=1e-4)
