"""Synthetic 1 µW through a lossy core segment. Guide axes coincide with bench axes."""
from os_photonics.hybrid_facet import solve
from os_photonics.hybrid_heat import grid
from os_photonics.utilities import guide
from os_physics import solve as physics

p = guide("hybrid_facet")["example"]
layer = dict(guide=p["left"],length_nm=500,k_core=.01,shape=[3,2,4],nodes=8)
trial = solve(**p,layers=[layer])["fine"]
loss = grid(trial,[[.001,0],[0,0]],index=0,heat_fraction=.5)
assert abs(loss["quadrature_delta_W"]) < 1e-15
# Only this core block conducts heat. Insulate all but the entrance.
thermal = dict(loss["grid"],k_W_mK=1,faces={"z-":dict(temperature_K=300)})
result = physics(dict(kind="thermal",grid=thermal))
power = sum(loss["heat_W"])
assert abs(sum(result["environment_W"])-power) < 1e-15
# Cross-section average reduces to the one-dimensional first moment.
dx,dy,dz = thermal["spacing_m"]
moment = sum((i//6+.5)*dz*w for i,w in enumerate(loss["heat_W"]))
rise = sum(result["temperature_K"][-6:])/6-300
assert abs(rise-moment/(6*dx*dy)) < 1e-9
print(loss["flux_loss_W"],loss["quadrature_delta_W"],power,rise)
