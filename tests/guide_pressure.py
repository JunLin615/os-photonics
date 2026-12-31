"""Prescribed bench spring follows a moving guide without using the snapped height."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.hybrid_heat import register_contacts

prior = runpy.run_path(str(Path(__file__).with_name("guide_moving_contact.py")))
case = prior["case"]
case["physics_source"] = "os-physics 879ea45"
patch = case["settings"]["contact_patches"][0]
del patch["resistance_m2K_W"]
law = dict(source="synthetic spring",reference_z_m=500e-9,preload_Pa=1e5,
           slope_Pa_m=1e12,tolerance_Pa=1,table=[[0,2e-7],[1e5,1.1e-7],[2e5,1e-8]])
patch["pressure_law"] = law
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
last = out["history"][-1]
contact, = last["contacts"]
p = 1e5+1e12*(contact["physical_z_m"]-500e-9)
assert p>1e5 and abs(contact["pressure_Pa"]-p)<1e-8
assert abs(last["next_contacts"][0]["pressure_Pa"]-p)<=1
r = 1.1e-7-(p-1e5)*1e-12
np.testing.assert_allclose(contact["resistance_m2K_W"],r)
k = np.array(out["mapping"]["thermal_mix"]["k_W_mK"])
flux = np.cumsum(out["mapping"]["covered_heat_W"][::-1])[::-1]
half = 6.25e-9/2/k
link = half+np.r_[0,half[:-1]]
link[contact["face"]] += r
np.testing.assert_allclose(out["thermal"]["temperature_K"],300+np.cumsum(flux*link)/(250e-9)**2,
                           rtol=1e-11)
print(p,r)
with np.testing.assert_raises(ValueError):
    register_contacts(case["settings"]["target"],out["report"],[dict(patch,pressure_law=dict(law,preload_Pa=3e5))])
