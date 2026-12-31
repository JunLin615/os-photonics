"""Piecewise-linear synthetic bow and infinitesimal spin in a nonmatching host."""
from itertools import permutations
import numpy as np
from os_photonics import hybrid_solid, port_receiver
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
band["frequencies_Hz"] = ["194e12"]
host = np.array([[x,y,z] for z in (0,250,500) for y in (-200,200) for x in (-200,200)])*1e-9
cells = [[i,i+a,i+a+b,i+7] for i in (0,4) for a,b,c in permutations([1,2,4])]
solid = dict(kind="solid",frame="bench",nodes_m=host.tolist(),tetrahedra=cells,
             materials=[dict(E_Pa=1e9,nu=.2)],material_ids=[0]*12)
x,y,z = host.T
u = np.column_stack((.008*np.minimum(z,500e-9-z)-.002*y,.002*x,np.zeros_like(z)))
result = dict(kind="solid",frame="bench",stress_Pa=[[0]*6]*12,
              displacement_m=u.tolist(),deformed_m=(host+u).tolist())
request = dict(groups=[list(range(12))],laws=case["settings"]["mechanics"]["laws"],
               strain_kind="total",tolerance_m=1e-18,solid=solid,result=result)
split = hybrid_solid.slices(band=band,mechanics=request,counts=[4])
assert band["parameters"]["layers"][0]["length_nm"]==500
report = hybrid_solid.return_band(band=split["band"],**split["mechanics"])
sections = report["mechanics"]["sections"]
np.testing.assert_allclose([r["center_nm"][0] for r in sections],[.5,1.5,1.5,.5],atol=1e-12)
np.testing.assert_allclose([r["spin_rad"] for r in sections],[.002]*4,atol=1e-15)
np.testing.assert_allclose([r["strain"][0][2] for r in sections],[.004,.004,-.004,-.004],atol=1e-15)
drive = dict(case["receiver"],lines=case["receiver"]["lines"][:1])
drive["reference_planes_nm"] = report["tables"][0]["reference_planes_nm"]
drive["lines"][0]["frequency_Hz"] = "194e12"
out = port_receiver.heat(report=report,heat_fraction=.5,**drive)
assert out["status"]=="computed" and len(out["grids"])==4
assert all(abs(g["angle_rad"]-.002)<1e-14 for g in out["grids"])
print(out["receiver"]["output_power"],[s["quadrature_delta_W"] for s in out["covered_sections"]])

# Independent cold split before fitting the thermal fixed point.
from os_photonics import hybrid_loop
case = guide("hybrid_loop")["example"]
case["band"]["frequencies_Hz"] = ["194e12"]
case["receiver"]["lines"] = [dict(case["receiver"]["lines"][0],frequency_Hz="194e12")]
case["settings"]["target"].update(origin_m=[-150e-9,-150e-9,0],spacing_m=[300e-9,300e-9,130e-9])
hot = hybrid_loop.solve(**case,axial_slices=[2])
assert hot["status"]=="converged",hot["status"]
assert len(hot["returned"]["mean_K"])==2 and len(hot["output_power"]["grids"])==2
print(hot["returned"]["mean_K"])
