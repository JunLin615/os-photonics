"""Axial cuts aligned to the thermal grid in a swept, photoelastic guide."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop, hybrid_solid
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics 51155b9"
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(shape=[1,1,1],nodes=12)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
mech.update(relief_snap_nm=.001,relief_sweep=True)
mech["solid"]["fixed"] = list(range(12))
mech["solid"]["materials"][0]["alpha_per_K"] = .0002
settings.update(save_previous_grid=True)
settings["thermal"]["faces"] = {"z-":dict(temperature_K=300),"z+":dict(temperature_K=315)}
settings["target"].update(shape=[1,1,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[300e-9,300e-9,130e-9])
cuts = [dict(cuts_nm=[130,390])]
out = hybrid_loop.solve(**case,axial_slices=cuts)
assert out["status"]=="converged",out["status"]
audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
check = audit(out,settings)
assert abs(check["generation_minus_bath_W"])<1e-14
report = out["returned"]["report"]
fields = report["solid_projection"]["fields"]
lengths = np.array([130.,260.,110.])
volumes = np.array([r["volume_m3"] for r in fields])
np.testing.assert_allclose(volumes,lengths*250**2*1e-27,rtol=1e-12)
means = out["returned"]["mean_K"]
assert np.all(np.diff(means)>1)
# Volume-mean axial strain equals net top-face extension divided by length.
z = np.array(out["returned"]["mechanical"]["displacement_m"])[4:,2]
expected = z @ np.array([2,1,1,2])/6/500e-9
strain = np.array([r["total"][2][2] for r in fields])
np.testing.assert_allclose(lengths@strain/500,expected,rtol=1e-12)
print(means,strain,check)
assert layer["length_nm"]==500 and len(mech["groups"])==1
plain = {k:v for k,v in mech.items() if k not in ("groups","laws","strain_kind")}
split = hybrid_solid.slices(band=band,mechanics=plain,counts=[2])
assert split["mechanics"]==plain
for bad in ([0],[500],[250,240],[100,100],[float("nan")]):
    with np.testing.assert_raises(ValueError):
        hybrid_solid.slices(band=band,mechanics=plain,counts=[dict(cuts_nm=bad)])
