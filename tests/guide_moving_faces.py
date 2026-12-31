"""Axial relief under a lateral thermal gradient with exterior planes held fixed."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics 3b4f004"
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=12)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
for key in ("groups","laws","strain_kind"):
    mech.pop(key)
mech.update(relief_snap_nm=.001)
mech["solid"]["materials"][0]["alpha_per_K"] = .001
settings.update(save_previous_grid=True)
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,1,4],spacing_m=[125e-9,250e-9,130e-9])
out = hybrid_loop.solve(**case)
print(out["status"],[(h["residual_K"],h["relief"]["planes_nm"]) for h in out["history"]])
assert out["status"]=="converged"
state = out["returned"]
profile = state["report"]["relief"]
assert len(profile["planes_nm"])==3 and len(out["mapping"]["slabs"])==2
assert out["history"][-1]["faces_settled"] and not out["history"][0]["faces_settled"]
check = audit(out,settings)
print(check)
assert abs(check["generation_minus_bath_W"])<1e-14
# At y=0, x=±62.5 nm, evaluate the two triangular exit patches directly.
z = np.array(state["mechanical"]["deformed_m"])[4:,2]*1e9
expected = np.round([.5*z[0]+.25*z[2]+.25*z[3], .25*z[0]+.25*z[1]+.5*z[3]],3)
np.testing.assert_allclose(profile["exit_nm"][0],expected,atol=1e-12,rtol=0)
assert out["history"][0]["relief"]["exit_nm"]!=profile["exit_nm"]
# Independent volume mean from lengths in the two columns.
temp = np.reshape(out["thermal"]["temperature_K"],(4,2))
length = np.clip(expected-130*np.arange(4)[:,None],0,130)
mean = (temp*length).sum()/length.sum()
assert abs(mean-state["mean_K"][0])<1e-10
assert out["output_drive"]["reference_planes_nm"]==drive["reference_planes_nm"]
# A temperature tolerance alone cannot accept changing faces.
settings.update(max_steps=2,tolerance_K=.01)
assert hybrid_loop.solve(**case)["status"]=="unresolved"
