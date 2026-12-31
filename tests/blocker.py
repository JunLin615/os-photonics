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
assert out["modes"][0]["visibility"]["blocked"]==16
assert min(p[0] for p in out["blocker"]["heat"]["points_m"]) > 300e-9
N = 64
pitch = 200/N
target = dict(frame=dict(path["frame"],origin_nm=[pitch/2,pitch/2-100,1000]),
              shape=[N,N],dx_nm=pitch,dy_nm=pitch)
flux = solve(**dict(path,steps=[target]))["steps"][0]["flux_z_W_m2"]
square = sum(map(sum,flux))*(pitch*1e-9)**2
face = out["blocker"]["modes"][0]["total_W"]
print(square,face,out["joint_heat"]["total_W"])
assert isclose(square,face,rel_tol=1e-4)
assert isclose(out["joint_heat"]["total_W"],.2*(face+out["modes"][0]["total_W"]))
inputs["blocker"].update(subdivisions=1,bands=[])
missing = return_surface(case,**inputs)
assert missing["joint_heat"] is None and len(missing["blocker"]["excluded"])==2
inputs["blocker"].update(fractions)
inputs["triangles"][2].reverse()
back = return_surface(case,**inputs)
assert back["joint_heat"] is None and back["blocker"]["excluded"][0]["signed_W"]<0

# Two independent clamped pads. Feed both loads back through OS Physics.
from os_physics import solve as physics
from os_photonics.camera_heat import steady

mesh = physics(dict(kind="mesh",shape=[1,1,1],size_m=[200e-9,200e-9,100e-9],frame="bench"))
nodes = [[x+dx,y-100e-9,z+dz] for dx,dz in [(-100e-9,2e-6),(0,1e-6)]
         for x,y,z in mesh["nodes_m"]]
def both(rows):
    return rows+[[i+8 for i in row] for row in rows]

cells = both(mesh["tetrahedra"])
fixed = [i+j for i in mesh["node_sets"]["z+"] for j in (0,8)]
structure = dict(nodes_m=nodes,tetrahedra=cells,material_ids=[0]*len(cells),frame="bench",
                 materials=[dict(E_Pa=1e9,nu=.25,alpha_per_K=5e-5)],
                 fixed=[3*i+j for i in fixed for j in range(3)])
triangles = both([list(reversed(row)) for row in mesh["faces"]["z-"]])
assembly = dict(structure=structure,triangles=triangles,reference_K=300,
                conductivity_W_mK=[1],fixed_K={str(i):300 for i in fixed},
                observe=mesh["node_sets"]["z-"],tolerance_m=1e-12)
state = steady(case,conversion=inputs["conversion"],blocker=inputs["blocker"],assembly=assembly,
               max_iterations=5,tolerance_W=1e-20,shadow_clearance_m=1e-12)
print(state["status"],state["history"])
assert state["status"]=="converged"
assert isclose(sum(state["equilibrium"]["sink_W"]),state["input_heat"]["total_W"],abs_tol=1e-18)

# The same opaque lip now participates in the echo solve.
screen = dict(frame=dict(path["frame"],origin_nm=[0,0,480]),dx_nm=180,dy_nm=180,
              shape=[1,1],r=[.5,0],t=[0,.8])
mirror = dict(source="synthetic echo",r=[.2,0],screens=[],max_sweeps=20,tolerance_V_m=1e-10)
joint = dict(case=case,conversion=inputs["conversion"],assembly=assembly,
             max_iterations=5,tolerance_W=1e-20,shadow_clearance_m=1e-12,
             blocker=dict(inputs["blocker"],bands=[dict(wavelength_nm=500,absorptance=.6,heat_fraction=.5)]),
             reflectors=dict(green=mirror))
direct = steady(**joint)["initial"]
for a,b in zip(direct["blocker"]["modes"][0]["signed_W"],state["initial"]["blocker"]["modes"][0]["signed_W"]):
    assert isclose(a,b,rel_tol=1e-12)
mirror.update(screens=[screen])
black = steady(**joint)
mirror.update(blocker_r=[.4,.1],radiation=dict(polar=24,azimuth=48))
bright = steady(**joint)
assert black["status"]==bright["status"]=="converged"
for key in ("material_conversion","blocker"):
    x,y = [run["optical"][key]["heat"]["total_W"] for run in (black,bright)]
    print(key,x,y)
    assert not isclose(x,y,rel_tol=1e-6)
result = bright["optical"]
assert isclose(result["joint_heat"]["total_W"],
               .2*result["modes"][0]["total_W"]+.3*result["blocker"]["modes"][0]["total_W"])
assert isclose(sum(bright["equilibrium"]["sink_W"]),bright["input_heat"]["total_W"],abs_tol=1e-18)
mirror.update(max_sweeps=1)
assert steady(**joint)["reason"]=="reflection_limit"
energy = result["energy"]
print(energy)
assert isclose(energy["heat_W"],result["joint_heat"]["total_W"])
assert isclose(energy["drive_W"],sum(energy[k] for k in (
    "forward_W","reverse_W","heat_W","nonthermal_W","unassigned_W")))
assert energy["screen_loss_W"]>0
assert isclose(energy["unassigned_W"],energy["screen_loss_W"]+energy["open_residual_W"])
assert isclose(energy["screen_loss_W"],
               result["returns"]["green"]["radiation"]["upstream"][0]["signed_loss_W"])
