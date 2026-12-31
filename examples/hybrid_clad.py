"""Synthetic core and cladding on a finite thermal grid."""
from os_photonics.hybrid_facet import solve
from os_photonics.hybrid_heat import grid
from os_photonics.utilities import guide
from os_physics import solve as physics

p = guide("hybrid_facet")["example"]
layer = dict(guide=p["left"],length_nm=500,k_core=.01,k_clad=.002,
             padding=[3,3],shape=[3,2,4],nodes=8)
trial = solve(**p,layers=[layer])["fine"]
loss = grid(trial,[[.001,0],[0,0]],index=0,heat_fraction=.5)
thermal = dict(loss["grid"],k_W_mK=[2 if s=="core" else 1 for s in loss["regions"]],
               faces={"z-":dict(temperature_K=300)})
result = physics(dict(kind="thermal",grid=thermal))
assert abs(sum(result["environment_W"])-sum(loss["heat_W"])) < 1e-15
assert abs(2*sum(loss["heat_W"])+loss["outside_W"]-loss["flux_loss_W"]) < 1e-15
print(loss["region_W"],loss["outside_W"],sum(loss["heat_W"]),max(result["temperature_K"]))
