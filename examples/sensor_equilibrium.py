"""Synthetic tilted detector with a cold back face and a free absorbing front."""
from math import isclose
from os_physics import solve
from os_photonics.camera_heat import steady
from os_photonics.utilities import guide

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
result = steady(case, conversion=conversion, assembly=assembly,max_iterations=8,tolerance_W=1e-15)
print(result["history"])
assert result["status"] == "converged" and len(result["history"])>1
assert all(abs(row["balance_W"]) < 1e-15 for row in result["history"])
assert isclose(result["reference"]["heat"]["total_W"],1.2280769590088926e-6)
state = result["equilibrium"]
assert not state["projection"]["uncovered_indices"]
assert isclose(sum(state["sink_W"]),result["input_heat"]["total_W"],abs_tol=1e-15)
