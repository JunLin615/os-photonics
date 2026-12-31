"""Optional OS Physics test, synthetic nonrigid motion and closed heat loop."""
from math import isclose
from os_photonics.camera_heat import return_surface, steady
from os_photonics.camera_readout import extract
from os_photonics.utilities import guide
from os_physics import solve

case = guide("aperture_camera")["example"]
case.update(observations=None)
for mode in case["modes"]:
    mode["path"]["plane"]["field_unit_v_m"] = 2e7
    mode["path"]["steps"][-1]["detector"]["save_subpixels"] = True
conversion = dict(source="synthetic uniform film", kind="synthetic", subpixels=True,
                  bands=[dict(wavelength_nm=w,absorptance=.8,heat_fraction=.25) for w in [500,600]])
mesh = solve(dict(kind="mesh", shape=[2,2,1], size_m=[200e-9,200e-9,100e-9],frame="bench"))
nodes = [[.8*(x-100e-9)+.6*z,y-100e-9,2e-6-.6*(x-100e-9)+.8*z] for x,y,z in mesh["nodes_m"]]
cells = mesh["tetrahedra"]
fixed = mesh["node_sets"]["z+"]
structure = dict(nodes_m=nodes,tetrahedra=cells,material_ids=[0]*len(cells),frame="bench",
                 materials=[dict(E_Pa=1e9,nu=.25,alpha_per_K=5e-5)],
                 fixed=[3*i+j for i in fixed for j in range(3)])
assembly = dict(structure=structure,triangles=mesh["faces"]["z-"],reference_K=300,
                conductivity_W_mK=[1],fixed_K={str(i):300 for i in fixed},
                observe=mesh["node_sets"]["z-"],tolerance_m=1e-12)
args = dict(conversion=conversion,nodes_m=nodes,triangles=assembly["triangles"],
            displacement_m=[[0,0,(x/1e-7)**2*1e-8] for x,y,z in nodes],
            mesh_frame="bench",source="synthetic bow",tolerance_m=1e-12)
bare = return_surface(case,**args)
spec = dict(source="synthetic echo",r=[.3,.1],screens=[],max_sweeps=12,tolerance_V_m=1e-8)
mirrors = dict(red=spec,green=spec)
direct = return_surface(case,reflectors=mirrors,**args)
assert direct["status"]=="propagated"
for m,n in zip(bare["modes"],direct["modes"]):
    assert all(isclose(x,y,rel_tol=1e-12) for x,y in zip(m["signed_W"],n["signed_W"]))
assert len({tuple(x) for x in direct["area_vectors_m2"]})>1
frame = dict(origin_nm=[0,0,1500],u=[.8,0,-.6],v=[0,1,0])
spec["screens"] = [dict(frame=frame,dx_nm=180,dy_nm=180,shape=[1,1],r=[.5,0],t=[0,.8])]
echo = return_surface(case,reflectors=mirrors,**args)
assert echo["status"]=="propagated"
heat = echo["material_conversion"]["heat"]["total_W"]
assert isclose(heat,.2*sum(m["total_W"] for m in echo["modes"]))
assert len(extract(echo,source="synthetic")["modes"])==2
dark = return_surface(case,reflectors={k:dict(spec,r=[0,0]) for k in mirrors},**args)
assert not isclose(heat,dark["material_conversion"]["heat"]["total_W"],rel_tol=1e-5)
loop = steady(case,conversion=conversion,assembly=assembly,max_iterations=8,
              tolerance_W=1e-15,reflectors=mirrors)
assert loop["status"]=="converged" and len(loop["history"])>1
assert abs(sum(loop["equilibrium"]["sink_W"])-loop["input_heat"]["total_W"])<1e-15
print(heat,dark["material_conversion"]["heat"]["total_W"],loop["history"])
spec.update(max_sweeps=1)
assert return_surface(case,reflectors=mirrors,**args)["reason"]=="reflection_limit"
spec.update(r=[.9,0])
try:
    return_surface(case,reflectors=mirrors,**args)
except ValueError as e:
    assert "absorption" in str(e)
else:
    raise AssertionError("inconsistent absorption accepted")
