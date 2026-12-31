"""Synthetic clamped-temperature entrance and a weakly lossy guided probe."""
from os_photonics import hybrid_band, hybrid_heat
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["layers"] = [dict(guide=p["left"],length_nm=500,k_core=.01,shape=[3,2,4],nodes=8)]
cold = hybrid_band.solve(parameters=p,frequencies_Hz=["194e12"],min_overlap=.9,source="synthetic")
request = dict(cold=cold,materials=[dict(reference_K=300,valid_K=[299,320],dn_dK=.001,dk_dK=.0001)],
               thermal=dict(k_W_mK=1,faces={"z-":dict(temperature_K=300)}),heat_fraction=.5,
               target=dict(frame="bench",origin_m=[-250e-9,-110e-9,0],shape=[3,2,4],
                           spacing_m=[500e-9/3,110e-9,125e-9]),tolerance_K=1e-6,source="synthetic",
               channels=["left0","right0"],reference_planes_nm=[0,500],phase="exp(-iwt)",power_unit="W",
               lines=[dict(frequency_Hz="194e12",incident=[[.005,0],[0,0]])])
r = hybrid_heat.steady(**request,max_steps=8)
assert r["status"]=="converged" and len(r["history"])>1
for row in r["history"]:
    assert abs(row["heat_W"]-row["environment_W"]) < 1e-15
assert hybrid_heat.steady(**request,max_steps=1)["status"]=="unresolved"
request["lines"][0]["frequency_Hz"] = "192e12"
assert hybrid_heat.steady(**request,max_steps=2)["status"]=="incomplete"
print(len(r["history"]),r["history"][-1])
request["lines"][0]["frequency_Hz"] = "194e12"
request["expansion_per_K"] = [[0,0,.001]]
assert hybrid_heat.steady(**request,max_steps=3)["status"]=="moved_exit"
assert hybrid_heat.steady(**request,max_steps=3,follow_exit=True)["status"]=="incomplete"
request["target"]["spacing_m"][2] = 130e-9
expanded = hybrid_heat.steady(**request,max_steps=8,follow_exit=True)
assert expanded["status"]=="converged"
length = expanded["returned"]["report"]["tables"][0]["reference_planes_nm"][1]
mean = expanded["returned"]["mean_K"][0]
assert abs(length-500*(1+.001*(mean-300))) < 1e-10
print(length,mean)
