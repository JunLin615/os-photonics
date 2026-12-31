"""Axial relief under a lateral thermal gradient with exterior planes held fixed."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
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
case["physics_source"] = "os-physics ad36bc7"
layer.update(length_nm=200)
other = dict(layer,length_nm=300,guide=dict(layer["guide"],n_core=3.42),k_core=.015)
band["parameters"]["layers"].append(other)
settings["materials"].append(dict(settings["materials"][0],dn_dK=.002))
out = hybrid_loop.solve(**case)
print(out["status"],[(h["residual_K"],h["relief"]["planes_nm"]) for h in out["history"]])
assert out["status"]=="converged"
state = out["returned"]
profile = state["report"]["relief"]
print(profile,state["mean_K"])
check = audit(out,settings)
print(check)
assert abs(check["generation_minus_bath_W"])<1e-14
assert abs(check["transfer_difference_W"])<1e-15
assert len(out["mapping"]["slabs"])==4
assert profile["column_sections"]==[[0,0],[1,0],[1,1],[-1,1]]
assert out["history"][0]["relief"]["joints_nm"]!=profile["joints_nm"]
assert out["history"][-1]["faces_settled"]
# Integrate the original materials over the thermal bins independently.
temp = np.reshape(out["thermal"]["temperature_K"],(4,2))
joint = np.array(profile["joints_nm"][0][0])
end = np.array(profile["exit_nm"][0])
def depth(z):
    return np.clip(z-130*np.arange(4)[:,None],0,130)
for i,length in enumerate((depth(joint),depth(end)-depth(joint))):
    assert abs(state["mean_K"][i]-(temp*length).sum()/length.sum())<1e-10
# The shorter upstream column must already use the downstream thermo-optic law.
mixed = state["report"]["tables"][0]["parameters"]["layers"][1]
for (n,k),i in zip(mixed["column_index"],[1,0]):
    base = (layer,other)[i]
    dt = state["mean_K"][i]-300
    assert abs(n-base["guide"]["n_core"]-dt*settings["materials"][i]["dn_dK"])<1e-12
    assert abs(k-base["k_core"]-dt*settings["materials"][i]["dk_dK"])<1e-12
