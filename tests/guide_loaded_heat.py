"""Synthetic receiver return recomputed with temperature-dependent guide response."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics 4acfff9"
settings = case["settings"]
settings.pop("mechanics")
settings["materials"][0].update(dk_dK=.003)
case["band"].update(frequencies_Hz=["194e12"],windows=[dict(id="spot",side="right",
    width_nm=[300,200],center_nm=[60,30],angle_rad=.3,distance_nm=0)])
drive = case["receiver"]
drive["lines"] = drive["lines"][:1]
free = hybrid_loop.solve(**case)
assert free["status"]=="converged"
load = dict(phase=drive["phase"],power_unit="W",basis="orthogonal_power_waves",uncovered=[],
    samples=[dict(status="solved",frequency_Hz="194e12",passive=True,power_unit="W",
                  channels=drive["channels"],reference_planes_nm=drive["reference_planes_nm"],
                  S=[[[0,.5*int(i==j)] for i in range(4)] for j in range(4)])])
settings["modal_return"] = dict(load=load,load_source="synthetic",max_condition=20)
hot = hybrid_loop.solve(**case)
assert hot["status"]=="converged",hot["status"]
assert hot["history"][0]["modal_return"]["loaded_lines"]!=hot["output_drive"]["lines"]
assert abs(hot["history"][-1]["heat_W"]-free["history"][-1]["heat_W"])>1e-9
a = np.array([complex(*z) for z in hot["output_drive"]["lines"][0]["incident"]])
b = np.array([complex(*z) for z in hot["output_power"]["receiver"]["lines"][0]["outgoing"]])
src = np.array([complex(*z) for z in drive["lines"][0]["incident"]])
np.testing.assert_allclose(a,src+.5j*b,atol=1e-17)
print(free["history"][-1]["heat_W"],hot["history"][-1]["heat_W"],hot["output_power"]["receiver"]["windows_W"])
load["samples"].clear()
gap = hybrid_loop.solve(**case)
assert gap["status"]=="incomplete" and gap["output_power"] is None and not gap["history"]
