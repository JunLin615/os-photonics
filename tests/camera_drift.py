"""Nonuniform hot gain, missing states and saturation-independent holdout."""
from math import isclose
from os_photonics.camera_readout import solve
from os_photonics.utilities import guide

case = guide("camera_readout")["example"]
drift = dict(source="synthetic linear response",kind="synthetic",instrument="camera",
             reference_K=300,valid_K=[295,310],valid_area_strain=[-.1,.1],
             bands=[dict(wavelength_nm=500,per_K=.02,per_area_strain=0),
                    dict(wavelength_nm=600,per_K=0,per_area_strain=-1)])
state = dict(temperature_K=[300,300,305,310],area_strain=[.1,0,0,0],drift=drift)
case["modes"][0]["signed_W"] = [0,0,0,4e-12]
case["modes"][1]["signed_W"] = [3.2e-12,0,0,0]
out = solve(**case,state=state)
value = out["comparison"]["calibration"]["pixels"][0][0]["predicted_DN"]
assert isclose(value,10+100*(4*1.2+1.6*.9)/8)
print(value)
state["temperature_K"][3] = 311
partial = solve(**case,state=state)
assert partial["outside_subcells"] == [3] and partial["acceptance"]["status"]=="unresolved"
state["temperature_K"][3] = 310
drift["bands"].pop()
assert solve(**case,state=state)["missing_modes"] == ["red"]
