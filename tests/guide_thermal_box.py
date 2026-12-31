"""Synthetic moving thermal boundaries with native linear solid and a fixed bath."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop, hybrid_solid
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics d63265d"
band = case["band"]
drive = case["receiver"]
band.update(frequencies_Hz=["194e12"])
drive.update(lines=[drive["lines"][0]])
settings = case["settings"]
settings.update(follow_solid_m=1e-15,save_previous_grid=True)
target = settings["target"]
target.update(spacing_m=[250e-9,250e-9,125e-9])
solid = settings["mechanics"]["solid"]
solid["materials"][0]["alpha_per_K"] = .001
# Check all six faces with independently applied diagonal strain + translation.
x = np.asarray(solid["nodes_m"])
scale = [1.01,.995,1.003]
offset = [2e-9,-3e-9,1e-9]
box = hybrid_solid.thermal_box(target,x,x*scale+offset)
np.testing.assert_allclose(box["origin_m"],np.asarray(target["origin_m"])*scale+offset,atol=1e-20)
np.testing.assert_allclose(box["spacing_m"],np.asarray(target["spacing_m"])*scale)
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
state = out["returned"]
last = out["history"][-1]
assert last["node_delta_m"] <= settings["follow_solid_m"]
assert out["history"][0]["node_delta_m"] > settings["follow_solid_m"]
length = max(z for x,y,z in state["sample_nodes_m"])
grid = out["mapping"]["grid"]
assert length>500e-9
np.testing.assert_allclose(grid["spacing_m"][2]*4,length,rtol=1e-14)
np.testing.assert_allclose(state["nodal_K"][:4],[out["thermal"]["temperature_K"][0]]*4)
assert out["output_drive"]["reference_planes_nm"][-1]>500
assert abs(audit(out,settings)["generation_minus_bath_W"])<1e-14
print(last)
last["node_delta_m"] += 1e-12
with np.testing.assert_raises_regex(ValueError,"moving thermal"):
    audit(out,settings)
# The same cold box held fixed cannot capture the expanded layer.
settings.pop("follow_solid_m")
assert hybrid_loop.solve(**case)["status"]=="incomplete"
