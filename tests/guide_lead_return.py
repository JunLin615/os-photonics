"""Two absorbing leads in a thermal circuit, including feedback at fixed bench planes."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics 3b4f004"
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
out = hybrid_loop.solve(**case)
assert out["status"]=="converged"
q = np.asarray(out["mapping"]["covered_heat_W"])
# Each thermal resistance carries all downstream heat to the cold z- face.
flux = np.cumsum(q[::-1])[::-1]
flux[0] *= .5
T = 300+np.cumsum(flux)*125e-9/(250e-9)**2
np.testing.assert_allclose(out["thermal"]["temperature_K"],T,rtol=1e-12)
state = out["returned"]
for side,expected in (("left",T[:2].mean()),("right",T[-2:].mean())):
    assert abs(state["lead_K"][side]["core"]-expected)<1e-9
    spec = state["report"]["tables"][0]["exterior_leads"][side]
    assert abs(spec["guide"]["n_core"]-3.48-.001*(expected-300))<1e-12
    assert abs(spec["k_core"]-.02-.0001*(expected-300))<1e-12
check = audit(out,settings)
print(state["lead_K"],check)
assert abs(check["generation_minus_bath_W"])<1e-14 and abs(check["transfer_difference_W"])<1e-15
assert abs(out["output_power"]["receiver"]["lines"][0]["balance_W"])<1e-15
target.update(shape=[1,1,7])
assert hybrid_loop.solve(**case)["mapping"]["uncovered_sections"]==["right"]
