"""Synthetic sensor lip moving across one of two coherent source samples."""
from math import isclose
from os_photonics.camera_heat import return_surface
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
case["observations"] = None
case["modes"] = case["modes"][:1]
path = case["modes"][0]["path"]
path["frame"]["origin_nm"] = [-200,0,0]
path["plane"].update(dx_nm=400,ex=[[[1,0],[.5,.3]]],ey=[[[0,0],[0,0]]])
path["steps"] = path["steps"][-1:]
step = path["steps"][0]
step.update(frame=dict(path["frame"],origin_nm=[0,0,2000]),subcells=1)
step["detector"].update(save_subpixels=True)
conversion = dict(subpixels=True,source="synthetic",kind="synthetic",
                  bands=[dict(wavelength_nm=500,absorptance=.8,heat_fraction=.25)])
# Reference detector at z=2 um and an opaque lip at z=1 um.
nodes = [[x*1e-9,y*1e-9,z*1e-9] for x0,z in [(-100,2000),(300,1000)]
         for x,y in [(x0,-100),(x0+200,-100),(x0+200,100),(x0,100)]]

def read(shift):
    result = return_surface(case,conversion=conversion,nodes_m=nodes,mesh_frame="bench",
                            displacement_m=[[0,0,0]]*4+[[shift*1e-9,0,0]]*4,
                            triangles=[[0,1,2],[0,2,3],[4,5,6],[4,6,7]],
                            tolerance_m=1e-12,shadow_clearance_m=1e-12,source="moving lip")
    assert result["status"]=="propagated"
    return result["modes"][0],result["material_conversion"]["heat"]["total_W"]

clear,_ = read(0)
shadow,heat = read(-300)
assert clear["visibility"]["blocked"]==0
assert shadow["visibility"]["blocked"]==16 and shadow["visibility"]["tested"]==32
path["plane"]["ex"][0][1] = [0,0]
reference,expected = read(0)
assert all(isclose(a,b) for a,b in zip(reference["signed_W"],shadow["signed_W"]))
assert isclose(heat,expected) and not isclose(clear["total_W"],shadow["total_W"])
print(clear["total_W"],shadow["total_W"],heat)
