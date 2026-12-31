"""Synthetic tensor, scalar reduction, missing material and moved heat grid."""
import json
import numpy as np
from os_photonics import hybrid_mechanics, hybrid_band, hybrid_heat, touchstone
from os_photonics.utilities import guide

p = guide("hybrid_mechanics")["example"]
p["band"]["frequencies_Hz"].append("191e12")
r = json.loads(json.dumps(hybrid_mechanics.solve(**p),allow_nan=False))
assert r["status"]=="partial" and r["samples"][2]["status"]=="unavailable_material"
assert r["mechanics"]["sections"][0]["normal_extension"]==[0,0,.002]
assert p["band"]["parameters"]["layers"][0]["length_nm"]==500
row = r["samples"][0]
sample = row["materials"][0]["sample"]
d = .002*(.1+.005*(row["wavelength_nm"]-1540))
assert abs(sample["delta_B"][0][1]-d)<1e-15
assert abs(sample["epsilon_lossless"][2][2]-1/(3.48**-2+d))<1e-13
cross = complex(*row["S"][3][0])
assert abs(cross)>1e-3
component = touchstone.export_snp(r)
assert len(touchstone.read_snp(**component)["samples"])==2
target = dict(frame="bench",origin_m=[-125e-9,-125e-9,0],shape=[2,1,2],spacing_m=[125e-9,250e-9,250.5e-9])
lines = [dict(frequency_Hz=f,incident=[[.001,0],[0,.001],[0,0],[0,0]]) for f in p["band"]["frequencies_Hz"]]
request = dict(report=r,target=target,heat_fraction=.5,source="synthetic",channels=component["channels"],
               phase="exp(-iwt)",reference_planes_nm=[0,0,501,501],power_unit="W")
heat = hybrid_heat.assemble(**request,lines=lines[:2],keep_weights=True)
assert heat["status"]=="mapped" and abs(heat["sections"][0]["quadrature_delta_W"])<1e-15
assert 0<sum(heat["covered_heat_W"])<2e-6
assert hybrid_heat.assemble(**request,lines=lines)["uncovered_incident_W"]==2e-6
print(cross,sum(heat["covered_heat_W"]),heat["sections"][0]["quadrature_delta_W"])
p["band"]["frequencies_Hz"]=["194e12"]
law = p["sections"][0]["photoelastic"]
law["strain"][0][1]=law["strain"][1][0]=-.001
assert abs(complex(*hybrid_mechanics.solve(**p)["samples"][0]["S"][3][0])+cross)<1e-11
law["strain"]=(np.eye(3)*.002).tolist()
layer = p["band"]["parameters"]["layers"][0]
layer.pop("k_core")
scalar = hybrid_mechanics.solve(**p)
layer["length_nm"]=501
layer["guide"]["n_core"]=(3.48**-2+d)**-.5
direct = hybrid_band.solve(**p["band"])
assert np.allclose(scalar["samples"][0]["S"],direct["samples"][0]["S"],rtol=0,atol=1e-11)
law["strain"][0][2]=law["strain"][2][0]=.001
tilted = hybrid_mechanics.solve(**p)["samples"][0]
assert tilted["status"]=="solved"
assert tilted["materials"][0]["sample"]["delta_B"][0][2] != 0
