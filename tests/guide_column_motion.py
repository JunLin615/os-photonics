"""Synthetic shared-frame shear reference and locally constrained column feedback."""
from itertools import permutations
import numpy as np
from os_photonics import hybrid_solid, hybrid_loop, port_receiver
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
band["frequencies_Hz"] = ["194e12"]
case["receiver"]["lines"] = [dict(case["receiver"]["lines"][0],frequency_Hz="194e12")]
layer = band["parameters"]["layers"][0]
layer.update(shape=[2,2,2],core_mask=[[True,False],[True,True]],nodes=10)
host = np.array([[x,y,z] for z in (0,500) for y in (-125,0,125) for x in (-125,0,125)])*1e-9
cells = [[i,i+a,i+a+b,i+13] for i in (0,1,3,4) for a,b,c in permutations([1,3,9])]
solid = dict(kind="solid",frame="bench",nodes_m=host.tolist(),tetrahedra=cells,
             materials=[dict(E_Pa=1e9,nu=.2)],material_ids=[0]*24)
laws = case["settings"]["mechanics"]["laws"]
for _,coeff in laws[0]["samples"]:
    coeff[4][4]=.1

def run(extra):
    u = np.zeros_like(host)
    u[:,0] = .002*host[:,2]+extra*abs(host[:,0])
    result = dict(kind="solid",frame="bench",stress_Pa=[[0]*6]*24,
                  displacement_m=u.tolist(),deformed_m=(host+u).tolist())
    report = hybrid_solid.return_band(band=band,groups=[list(range(24))],laws=laws,
        strain_kind="total",tolerance_m=1e-18,solid=solid,result=result,clip=True,spin=True)
    drive = dict(case["receiver"],reference_planes_nm=report["tables"][0]["reference_planes_nm"])
    output = port_receiver.heat(report=report,heat_fraction=.5,**drive)
    assert abs(output["covered_sections"][0]["quadrature_delta_W"]) < 1e-15
    return np.asarray(report["samples"][0]["S"]),report

reference,_ = run(0)
layer["column_index"] = [[3.48,.01],[1.44,0],[3.48,.01],[3.48,.01]]
uniform,_ = run(0)
difference = abs(reference-uniform).max()
assert difference < 1e-10
changed,report = run(.005)
strain = np.asarray(report["solid_projection"]["fields"][0]["column_strain"])
np.testing.assert_allclose(strain[:,0,0],[-.005,-.005,.005],atol=1e-15)
np.testing.assert_allclose(strain[:,0,2],.001,atol=1e-15)
assert abs(changed-uniform).max()>1e-4
print(difference,abs(changed-uniform).max())
del layer["column_index"]
settings = case["settings"]
settings.update(transverse=True)
settings["mechanics"].update(clip=True)
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
case["physics_source"]="os-physics 07801e7"
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
assert np.ptp(out["returned"]["column_K"][0])>1e-6
fields = out["returned"]["report"]["solid_projection"]["fields"][0]
assert np.ptp(np.array(fields["column_strain"])[:,2,2])>1e-10
last = out["history"][-1]
assert last["grid_delta_K"]<=last["residual_K"]<=settings["tolerance_K"]
assert abs(last["heat_W"]-last["environment_W"])<1e-14
print(last)
