"""Linear thermoelastic constraint and two-line optical return on a synthetic square core."""
import itertools
import json
import numpy as np
from os_physics import solve
from os_photonics import hybrid_solid, hybrid_heat
from os_photonics.utilities import guide

case = guide("hybrid_mechanics")["example"]
band = case["band"]
law = case["sections"][0]["photoelastic"]
law.pop("strain")
nodes = [[x,y,z] for z in [0,500e-9] for y in [-125e-9,125e-9] for x in [-125e-9,125e-9]]
cells = [[0,a,a+b,7] for a,b,c in itertools.permutations([1,2,4])]
# Laterally locked, fixed inlet, traction-free exit.
solid = dict(kind="solid",frame="bench",nodes_m=nodes,tetrahedra=cells,
             fixed=[i for i in range(24) if i<12 or i%3!=2],delta_K=[20]*8,
             materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*6)
result = solve(solid)
request = dict(band=band,solid=solid,result=result,groups=[list(range(6))],
               laws=[law],strain_kind="elastic",tolerance_m=1e-18,zero_shear_below=1e-16)
r = hybrid_solid.return_band(**request)
f = r["solid_projection"]["fields"][0]
assert np.allclose(f["stress_Pa"],[-7e10*.0004/.75]*2+[0]*4,atol=1e-6)
assert np.allclose(f["total"],np.diag([0,0,.0004*1.25/.75]),rtol=0,atol=1e-15)
assert np.allclose(f["elastic"],np.asarray(f["total"])-.0004*np.eye(3))
assert r["solved"]==2
t = r["tables"][0]
assert abs(t["reference_planes_nm"][-1]-500-1/3)<1e-12
heat = hybrid_heat.band(report=r,index=0,heat_fraction=.5,source="synthetic",channels=t["channels"],
        reference_planes_nm=t["reference_planes_nm"],phase=r["phase"],power_unit="W",
        lines=[dict(frequency_Hz=hz,incident=[[.001,0],[0,0],[0,0],[0,0]]) for hz in band["frequencies_Hz"]])
assert heat["status"]=="computed" and abs(heat["covered"]["quadrature_delta_W"])<1e-15
print(json.dumps(f),result["residual_N"],sum(heat["covered"]["heat_W"]))
with np.testing.assert_raises(ValueError):
    hybrid_solid.project(**dict(request,groups=[[0,1,2,3,4]]))
