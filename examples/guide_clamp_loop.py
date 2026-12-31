"""Synthetic two-frequency thermal and constrained solid feedback."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
solid = case["settings"]["mechanics"]["solid"]
fixed = dict(case,settings=dict(case["settings"],max_steps=1,follow_exit=False))
assert hybrid_loop.solve(**fixed)["status"]=="moved_exit"
out = hybrid_loop.solve(**case)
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
