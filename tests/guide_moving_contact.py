"""A freely expanding guide carries its end resistance across a thermal node."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.hybrid_heat import register_contacts
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750],
            exterior_leads={s:dict(k_core=.02,shape=[2,1,2],nodes=12) for s in ("left","right")})
band["parameters"]["layers"][0].update(nodes=12)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
drive["lines"][0]["incident"][2] = [0,.001]
settings.pop("mechanics")
law = settings["materials"][0]
settings.update(lead_materials=dict(left=law,right=law))
target = settings["target"]
target.update(origin_m=[-125e-9,-125e-9,-250e-9],shape=[1,1,8],spacing_m=[250e-9,250e-9,125e-9])
settings.update(transverse=True,section_k_W_mK=[[2,1]],lead_k_W_mK=dict(left=[3,1],right=[4,1]))
right = dict(z_m=500e-9,xy_m=[-125e-9,-125e-9,125e-9,125e-9],resistance_m2K_W=1.1e-7)
case["physics_source"] = "os-physics 87f73d4"
patch = dict(right,boundary=1,max_shift_m=3.125e-9)
del patch["z_m"]
settings.update(contact_patches=[patch],expansion_per_K=[[0,0,.03]])
settings["target"].update(shape=[1,1,160],spacing_m=[250e-9,250e-9,6.25e-9])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
history = out["history"]
initial,last = [r["contacts"][0] for r in (history[0],history[-1])]
print(initial,last)
assert last["face"]>initial["face"]==120 and history[-1]["contacts_settled"]
np.testing.assert_allclose(last["physical_z_m"],500e-9*(1+.03*(history[-1]["input_K"][0]-300)))
mix = out["mapping"]["thermal_mix"]
k = np.array(mix["k_W_mK"])
flux = np.cumsum(out["mapping"]["covered_heat_W"][::-1])[::-1]
half = 6.25e-9/2/k
link = half+np.r_[0,half[:-1]]
link[last["face"]] += patch["resistance_m2K_W"]
np.testing.assert_allclose(out["thermal"]["temperature_K"],300+np.cumsum(flux*link)/(250e-9)**2,
                           rtol=1e-11)
with np.testing.assert_raises(ValueError):
    register_contacts(settings["target"],out["report"],[dict(patch,max_shift_m=0)])
