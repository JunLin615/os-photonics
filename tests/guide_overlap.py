"""Two rotated guide regions cutting an unrelated host mesh under affine motion."""
from itertools import permutations
import math
import numpy as np
from os_photonics import hybrid_solid
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
layer = band["parameters"]["layers"][0]
layer["guide"].update(angle_rad=.3,center_nm=[20,-30])
band["parameters"]["layers"]=[dict(layer,length_nm=d) for d in (200,300)]
nodes = np.array([[x,y,z] for z in [-100,700] for y in [-300,300] for x in [-400,400]])*1e-9
cells = [[0,a,a+b,7] for a,b,c in permutations([1,2,4])]
solid = dict(kind="solid",frame="bench",nodes_m=nodes.tolist(),tetrahedra=cells,
             materials=[dict(E_Pa=1e9,nu=.2,alpha_per_K=1e-5)],material_ids=[0]*6,delta_K=[10]*8)
grad = np.array([[.001,.0002,0],[.0002,-.001,0],[0,0,.002]])
motion = nodes @ grad
result = dict(kind="solid",frame="bench",stress_Pa=[[1,2,3,0,0,0]]*6,
              displacement_m=motion.tolist(),deformed_m=(nodes+motion).tolist())
request = dict(solid=solid,result=result,band=band,groups=[list(range(6))]*2,
               laws=case["settings"]["mechanics"]["laws"]*2,strain_kind="elastic",
               tolerance_m=1e-18,clip=True)
r = hybrid_solid.return_band(**request)
assert r["solved"]==2
for f,length in zip(r["solid_projection"]["fields"],[200,300]):
    assert np.allclose(f["elastic"],grad-.0001*np.eye(3),rtol=0,atol=1e-15)
    assert math.isclose(sum(v for _,v in f["cell_overlap_m3"]),250**2*length*1e-27)
    assert len(f["cell_overlap_m3"])>1
    c,s = math.cos(.3),math.sin(.3)
    axes = np.array([[c,-s],[s,c]])
    shift = np.array([20,-30]) @ grad[:2,:2] @ axes
    stretch = (axes.T @ grad[:2,:2] @ axes).diagonal()
    assert np.allclose(np.array(f["face_m"])[:2]*1e9,
                       shift[:,None]+stretch[:,None]*[-125,125],rtol=0,atol=1e-13)
assert abs(r["tables"][0]["reference_planes_nm"][-1]-501)<1e-10
with np.testing.assert_raises_regex(ValueError,"incomplete"):
    hybrid_solid.project(**dict(request,groups=[[0],list(range(6))]))
print(r["solid_projection"]["fields"][0]["cell_overlap_m3"])

# Split each host cell into eight boxes, each with six independent tetrahedra.
fine = np.array([[x,y,z] for z in [-100,300,700] for y in [-300,0,300] for x in [-400,0,400]])*1e-9
mesh = [[i,i+a,i+a+b,i+13] for i in (0,1,3,4,9,10,12,13) for a,b,c in permutations([1,3,9])]
body = dict(solid,nodes_m=fine.tolist(),tetrahedra=mesh,material_ids=[0]*48,delta_K=[10]*27)
response = dict(result,stress_Pa=result["stress_Pa"]*8,displacement_m=(fine@grad).tolist(),
                deformed_m=(fine+fine@grad).tolist())
q = hybrid_solid.project(**dict(request,solid=body,result=response,groups=[list(range(48))]*2))
for a,b in zip(q["fields"],r["solid_projection"]["fields"]):
    assert np.allclose(a["face_m"],b["face_m"],atol=1e-22,rtol=0)
    assert np.allclose(a["total"],b["total"],atol=1e-15,rtol=0)
