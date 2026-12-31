"""Independently generated complex coordinate changes on an affine two-mode device."""
from copy import deepcopy
import json
import subprocess
import sys
import numpy as np
from os_photonics import port_receiver,hybrid_heat,hybrid_band
from os_photonics.utilities import guide

def pairs(x):
    return np.stack((x.real,x.imag),axis=-1).tolist()

def device(t):
    return np.array([[.1*t,.4j],[.2-.1j*t,.5]])

report = dict(samples=[],uncovered=[],phase="exp(-iwt)",power_unit="W",basis="orthogonal_power_waves")
gauges = []
for t,f in enumerate(["193e12","194e12","195e12"]):
    u = np.array([[1,1j],[1j,1]])/np.sqrt(2) if t==1 else np.eye(2)
    v = np.array([[0,1j],[-1,0]]) if t==2 else np.eye(2)
    names = ["a","b"]
    gauges.append(dict(source="synthetic alignment",frequency_Hz=f,native_channels=names,common_channels=["x","y"],
                       incident=pairs(u),outgoing=pairs(v)))
    report["samples"].append(dict(status="solved",frequency_Hz=f,passive=True,channels=names,
        reference_planes_nm=[0,0],power_unit="W",S=pairs(v@device(t)@u.conj().T),
        lead_absorption=dict(left=pairs(np.diag([.1,.2]))),
        other_guided=[dict(side="right",S=pairs(np.array([.2j,.1])))]))
a = np.array([1,.3j])
request = dict(report=report,source="synthetic",channels=["x","y"],reference_planes_nm=[0,0],
               phase="exp(-iwt)",power_unit="W",gauges=gauges,
               lines=[dict(frequency_Hz=f,incident=pairs(a)) for f in ("194e12","194.5e12")])
extra = dict(knots_Hz=["193e12","195e12"],tolerance=1e-10,max_step_Hz="2e12")
data = json.loads(subprocess.check_output([sys.executable,"-IS",port_receiver.__file__,"--interpolate"],
           input=json.dumps(dict(request,**extra)),text=True))
assert data["gauges"]==gauges
print(data["segments"],data["output_power"])
for line,t in zip(data["lines"],[1,1.5]):
    np.testing.assert_allclose(line["outgoing"],pairs(device(t)@a),atol=1e-15)
exact = port_receiver.solve(**request)["lines"][0]
b = np.array([.7,1.3j])/np.sqrt(2)
np.testing.assert_allclose(exact["native_incident"],pairs(b))
np.testing.assert_allclose(exact["lead_absorbed_W"]["left"],np.dot([.1,.2],abs(b)**2))
np.testing.assert_allclose(exact["other_guided_W"]["right"],abs(np.dot([.2j,.1],b))**2)
for i in range(4):
    bad = deepcopy(request)
    if i==0:
        bad["gauges"].pop()
    elif i==1:
        bad["gauges"][1]["incident"][0][0][0] = .2
    elif i==2:
        bad["report"]["samples"][1]["reference_planes_nm"] = [0,1]
    else:
        bad["gauges"][0]["native_channels"] = ["b","a"]
    with np.testing.assert_raises(ValueError):
        port_receiver.interpolate(**bad,**extra)
# A launch swap must also reach native spatial loss matrices.
p = guide("hybrid_loop")["example"]
p["band"]["frequencies_Hz"] = ["194e12"]
native = hybrid_band.solve(**p["band"])
drive = p["receiver"]
drive.update(lines=[drive["lines"][0]])
drive["lines"][0]["incident"][2] = [.001,.001]
base = port_receiver.heat(report=native,heat_fraction=1,**drive)
swap = np.eye(4)[[1,0,2,3]]
drive.update(gauges=[dict(source="swap",frequency_Hz="194e12",native_channels=drive["channels"],common_channels=drive["channels"],
                          incident=pairs(swap),outgoing=pairs(swap))])
drive["lines"][0]["incident"] = (swap@drive["lines"][0]["incident"]).tolist()
control = port_receiver.heat(report=native,heat_fraction=1,**{k:v for k,v in drive.items() if k!="gauges"})
assert max(abs(np.subtract(control["covered_sections"][0]["heat_W"],base["covered_sections"][0]["heat_W"])))>1e-10
moving = port_receiver.heat(report=native,heat_fraction=1,**drive)
section = hybrid_heat.band(report=native,heat_fraction=1,index=0,**drive)
for grid in [moving["grids"][0],section["grid"]]:
    np.testing.assert_allclose(grid["generation_W_m3"],base["grids"][0]["generation_W_m3"],rtol=1e-12)
print(base["covered_sections"][0]["heat_W"])
