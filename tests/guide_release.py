"""Thermal opening of an axial fixture and independent series compliance."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.hybrid_heat import register_contacts

data = runpy.run_path(str(Path(__file__).with_name("guide_pressure.py")))
case,patch,law = [data[k] for k in ("case","patch","law")]
case["physics_source"] = "os-physics 3d398a5"
law.update(unilateral=dict(support_N_m=.125,gap_k_W_mK=.1,tolerance_m=1e-12))
area = (250e-9)**2
closed, = register_contacts(case["settings"]["target"],data["out"]["report"],[patch])
stroke = closed["physical_z_m"]-500e-9+1e5/1e12
force = stroke/(1/.125+1/(area*1e12))
np.testing.assert_allclose([-closed["reaction_z_N"],closed["pressure_Pa"]*area,
                            closed["support_travel_m"]*.125],force)
assert closed["gap_m"]==0 and not closed["separated"]
law.update(preload_Pa=2000,slope_Pa_m=-1e12)
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
first,last = [step["contacts"][0] for step in (out["history"][0],out["history"][-1])]
assert first["reaction_z_N"]>0 and last["separated"] and last["reaction_z_N"]==0
gap = last["physical_z_m"]-502e-9
r = 2e-7+gap/.1
np.testing.assert_allclose([last["gap_m"],last["resistance_m2K_W"]],[gap,r])
k = np.array(out["mapping"]["thermal_mix"]["k_W_mK"])
flux = np.cumsum(out["mapping"]["covered_heat_W"][::-1])[::-1]
half = 6.25e-9/2/k
link = half+np.r_[0,half[:-1]]
link[last["face"]] += r
np.testing.assert_allclose(out["thermal"]["temperature_K"],300+np.cumsum(flux*link)/area,rtol=1e-11)
print(force,gap,r)
