"""Synthetic tilted returns, absorption, displaced thermal equilibrium and CSV scoring."""
from sys import argv
from os_physics import solve
from os_photonics import archive
from os_photonics.utilities import guide

camera = guide("aperture_camera")["example"]
drives = []
for mode in camera["modes"]:
    scatter = guide("aperture_return")["example"]
    scatter["plane"] = mode["path"]["plane"]
    scatter["plane"]["field_unit_v_m"] = 2e7
    scatter["screens"] = scatter["screens"][:1]
    scatter["radiation"] = dict(polar=8,azimuth=16)
    detector = mode["path"]["steps"][-1]
    detector["detector"]["save_subpixels"] = True
    drives.append(dict(id=mode["id"],scattering=scatter,side="transmitted",steps=[detector]))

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
thermal = dict(conversion=conversion,assembly=assembly,max_iterations=8,tolerance_W=1e-15)
frame = dict(id="held",source="synthetic",kind="synthetic",split="holdout",shape=[1,1],
             csv_text="row,column,raw_DN\n0,0,54\n")
arguments = dict(source="synthetic receiver",instrument=dict(drives=drives,thermal=thermal),
                 calibration=dict(camera["calibration"],flat_W_m2=2e8),response=camera["response"],
                 observations=[frame],criterion=dict(holdout_ids=["held"],max_chi2=4))
rows = [dict(id="hot",request=dict(utility="camera_readout",arguments=arguments),
             paths=[["acceptance"],["signed_active_W"]])]
index = archive.write(argv[1],rows,source="synthetic two-color thermal instrument")
assert index["entries"][0]["ok"],index
assert all(r["ok"] for r in archive.replay(argv[1],atol=0,rtol=0))
out = archive.read(argv[1],"hot")["result"]
print(out["acceptance"],out["thermal"]["history"])
from os_photonics.camera_readout import solve as read
assert read(**out["readout_input"])["acceptance"]==out["acceptance"]
thermal.update(max_iterations=1,tolerance_W=0)
assert read(**arguments)["reason"]=="iteration_limit"
