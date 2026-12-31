"""Synthetic two-frequency thermal and constrained solid feedback."""
import itertools
import numpy as np
from os_photonics import hybrid_band, hybrid_heat
from os_photonics.utilities import guide

case = guide("hybrid_mechanics")["example"]
cold = hybrid_band.solve(**case["band"])
law = case["sections"][0]["photoelastic"]
law.pop("strain")
# Independent synthetic calibration of normal components only.
for _,coeff in law["samples"]:
    for i in range(3,6):
        coeff[i][i]=0
nodes = [[x,y,z] for z in [0,500e-9] for y in [-125e-9,125e-9] for x in [-125e-9,125e-9]]
cells = [[0,a,a+b,7] for a,b,c in itertools.permutations([1,2,4])]
solid = dict(kind="solid",frame="bench",nodes_m=nodes,tetrahedra=cells,
             fixed=[i for i in range(24) if i<12 or i%3!=2],
             materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*6)
mechanics = dict(solid=solid,groups=[list(range(6))],laws=[law],strain_kind="elastic",
                 stress_free_K=300,tolerance_m=1e-18)
t = cold["tables"][0]
args = dict(cold=cold,materials=[dict(reference_K=300,valid_K=[299,340],dn_dK=.001,dk_dK=.0001)],
            thermal=dict(k_W_mK=1,faces={"z-":dict(temperature_K=300)}),heat_fraction=.5,
            target=dict(frame="bench",origin_m=[-125e-9,-125e-9,0],shape=[1,1,4],
                        spacing_m=[250e-9,250e-9,130e-9]),tolerance_K=1e-6,source="synthetic",
            channels=t["channels"],reference_planes_nm=t["reference_planes_nm"],phase=cold["phase"],
            power_unit="W",mechanics=mechanics,lines=[dict(frequency_Hz=f,incident=[[.003,0],[0,0],[0,0],[0,0]])
                                                     for f in case["band"]["frequencies_Hz"]])
assert hybrid_heat.steady(**args,max_steps=1)["status"]=="moved_exit"
out = hybrid_heat.steady(**args,max_steps=8,follow_exit=True)
assert out["status"]=="converged"
last = out["history"][-1]
assert 0<last["grid_delta_K"]<=1e-6 and last["mechanical_residual_N"]<1e-15
assert abs(last["heat_W"]-last["environment_W"])<1e-15
back = out["returned"]
assert np.allclose(back["nodal_K"],[out["thermal"]["temperature_K"][i] for i in [0]*4+[3]*4])
assert back["report"]["tables"][0]["reference_planes_nm"][-1]>500
assert back["report"]["solid_projection"]["fields"][0]["stress_Pa"][0]<0
assert "delta_K" not in solid
print(len(out["history"]),last,back["nodal_K"])
