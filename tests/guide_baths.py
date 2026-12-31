"""Synthetic tilted cooling surface and native local thermal feedback."""
import numpy as np
from os_photonics import hybrid_loop,hybrid_solid
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
case["physics_source"]="os-physics 56cec0a"
case["band"].update(frequencies_Hz=["194e12"])
case["receiver"]["lines"] = case["receiver"]["lines"][:1]
settings = case["settings"]
solid = settings["mechanics"]["solid"]
solid["fixed"] = list(range(12))
patch = dict(triangles=[[4,5,7],[4,6,7]],h_W_m2K=1e7,ambient_K=300)
settings.update(surface_patches=[patch],follow_solid_m=1e-15)
settings["thermal"].pop("faces")
target = settings["target"]
target.update(shape=[2,2,5],spacing_m=[125e-9,125e-9,125e-9])
nodes = np.asarray(solid["nodes_m"])
def evaluate():
    return hybrid_solid.surface_baths(target=target,solid=solid,moved=nodes,patches=[patch])

flat = evaluate()
assert len(flat["convection"])==4
nodes[4:,2] += .1*nodes[4:,0]
tilted = evaluate()
np.testing.assert_allclose(tilted["patches"][0]["area_m2"],(250e-9)**2*np.sqrt(1.01),rtol=1e-13,atol=0)
assert set(i for i,h,t in tilted["convection"])=={12,14,17,19}
with np.testing.assert_raises_regex(ValueError,"exterior"):
    hybrid_solid.surface_baths(target=target,solid=solid,moved=nodes,patches=[patch,patch])
# Move away from the internal cell interface for the feedback case.
target.update(spacing_m=[125e-9,125e-9,110e-9])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
last = out["history"][-1]
area = last["surface_baths"]["patches"][0]["area_m2"]
assert area>flat["patches"][0]["area_m2"]
power = sum(h*(out["thermal"]["temperature_K"][i]-t) for i,h,t in last["surface_baths"]["convection"])
print(area,power,last["heat_W"])
assert abs(power-last["heat_W"])<1e-14
