"""Feed transverse thermo-optics while a tilted end moves through the thermal grid."""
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
            exterior_leads=dict(right=dict(k_core=.02,shape=[2,1,2],nodes=12)))
band["parameters"]["layers"][0].update(nodes=12)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
for key in ("groups","laws","strain_kind"):
    mech.pop(key)
mech.update(relief_snap_nm=.001)
mech["solid"]["materials"][0]["alpha_per_K"] = .001
settings.update(save_previous_grid=True,lead_transverse=True,
                lead_materials=dict(right=settings["materials"][0]))
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,1,6],spacing_m=[125e-9,250e-9,125e-9])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged"
state = out["returned"]
z = state["report"]["relief"]["planes_nm"][-1]
temp = np.reshape(out["thermal"]["temperature_K"],(6,2))
expected = ((625-z)*temp[4]+125*temp[5])/(750-z)
np.testing.assert_allclose(state["lead_column_K"]["right"],expected,rtol=1e-12)
lead = state["report"]["tables"][0]["exterior_leads"]["right"]
np.testing.assert_allclose(lead["column_index"],np.array([3.48,.02])+(expected[:,None]-300)*[.001,.0001])
assert abs(audit(out,settings)["generation_minus_bath_W"])<1e-14
def matrix(run):
    return np.asarray(run["returned"]["report"]["samples"][0]["S"])
mean = hybrid_loop.solve(**dict(case,settings=dict(settings,lead_transverse=False)))
delta = np.max(abs(matrix(out)-matrix(mean)))
assert delta>1e-6
print(z,expected,delta)
