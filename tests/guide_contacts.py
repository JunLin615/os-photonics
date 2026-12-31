"""Independent series and parallel network on an eight-cell guide with leads."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop

case = runpy.run_path(str(Path(__file__).with_name("guide_lead_return.py")))["case"]
case["physics_source"] = "os-physics e81b41c"
settings = case["settings"]
settings["target"].update(shape=[1,1,8])
R = 1.1e-7
left = dict(z_m=0,xy_m=[-125e-9,-125e-9,0,125e-9],resistance_m2K_W=R)
right = dict(z_m=500e-9,xy_m=[-125e-9,-125e-9,125e-9,125e-9],resistance_m2K_W=R)
settings.update(transverse=True,section_k_W_mK=[[2,1]],lead_k_W_mK=dict(left=[3,1],right=[4,1]),
                contact_patches=[left,right])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged"
mix = out["mapping"]["thermal_mix"]
k = np.array([3,3,2,2,2,2,4,4])
np.testing.assert_allclose(mix["k_W_mK"],k)
q = np.asarray(out["mapping"]["covered_heat_W"])
flux = np.cumsum(q[::-1])[::-1]
half = 125e-9/2/k
link = half+np.r_[0,half[:-1]]
link[2] = 2/(1/link[2]+1/(link[2]+R))
link[6] += R
expected = 300+np.cumsum(flux*link)/(250e-9)**2
print(mix["contacts"],expected)
np.testing.assert_allclose(out["thermal"]["temperature_K"],expected,rtol=1e-12)
assert abs(out["history"][-1]["environment_W"]-q.sum())<1e-14
from os_photonics.hybrid_heat import axial_contacts
for patches in ([left,left],[dict(left,z_m=1e-9)]):
    with np.testing.assert_raises(ValueError):
        axial_contacts(settings["target"],k,patches)
