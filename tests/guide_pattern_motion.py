"""Rigid frame and strain of a masked guide in a nonuniform synthetic solid."""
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
grad = np.array([[.001,.003,0],[-.003,-.002,0],[.002,0,.001]])
u = host @ grad + [1e-9,-2e-9,0]
# Move a vertex belonging only to the omitted corner.
u[2] += [4e-9,3e-9,1e-9]
result = dict(kind="solid",frame="bench",stress_Pa=[[0]*6]*24,
              displacement_m=u.tolist(),deformed_m=(host+u).tolist())
laws = case["settings"]["mechanics"]["laws"]
for _,coeff in laws[0]["samples"]:
    coeff[4][4]=.1
request = dict(band=band,groups=[list(range(24))],laws=laws,
               strain_kind="total",tolerance_m=1e-18,solid=solid,result=result,clip=True,spin=True)
report = hybrid_solid.return_band(**request)
field = report["solid_projection"]["fields"][0]
section = report["mechanics"]["sections"][0]
np.testing.assert_allclose(field["column_volume_m3"],[125**2*500e-27]*3,rtol=1e-12,atol=0)
np.testing.assert_allclose(field["total"],(grad+grad.T)/2,atol=1e-15)
np.testing.assert_allclose(section["center_nm"],[1.5,-2],atol=1e-12)
np.testing.assert_allclose(section["spans_nm"],[250.25,249.5,500.5],atol=1e-12)
assert abs(section["spin_rad"]-.003)<1e-15
drive = dict(case["receiver"],reference_planes_nm=report["tables"][0]["reference_planes_nm"])
output = port_receiver.heat(report=report,heat_fraction=.5,**drive)
delta = output["covered_sections"][0]["quadrature_delta_W"]
assert abs(delta)<1e-15
print(field["column_volume_m3"],section["center_nm"],delta)
with np.testing.assert_raises_regex(ValueError,"incomplete"):
    hybrid_solid.project(**dict(request,groups=[list(range(18))]))
case["settings"]["mechanics"].update(clip=True)
case["settings"]["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
run = hybrid_loop.solve(**case)
assert run["status"]=="converged",run["status"]
print(run["history"][-1])
