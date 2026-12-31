"""Return a fraction of both guided outputs. Compare to independent round trips."""
from copy import deepcopy
import json
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_band, port_receiver
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=p["left"],k_core=.01,length_nm=400,shape=[1,1,2])]
windows = [dict(id="spot",side="right",width_nm=[300,200],center_nm=[70,-40],angle_rad=.3,distance_nm=50)]
freq = ["250e12","249e12"]
report = hybrid_band.solve(parameters=p,source="synthetic",min_overlap=.9,frequencies_Hz=freq,windows=windows)
load = {k:deepcopy(report[k]) for k in ("phase","basis","power_unit","uncovered","samples")}
r = np.array([[.2j,.1],[.15,-.4j]])
def pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()
for row in load["samples"]:
    row["S"] = pairs(r)
    row.pop("windows")
src = np.array([.01,.004j])
request = dict(report=report,source="synthetic",power_unit="W",channels=["left0","right0"],
               phase="exp(-iwt)",reference_planes_nm=[0,400],
               lines=[dict(frequency_Hz=f,incident=pairs(src)) for f in freq])
job = dict(request,load=load,load_source="synthetic network",max_condition=100)
result = json.loads(subprocess.check_output([sys.executable,"-I",port_receiver.__file__,"--feedback"],
                                            input=json.dumps(job),text=True))
assert result["status"]=="computed"
heated = port_receiver.heat(**dict(request,lines=result["loaded_lines"]),heat_fraction=1)
for check,line in zip(result["checks"],heated["receiver"]["lines"]):
    a = src
    for _ in range(45):
        trial = dict(frequency_Hz=check["frequency_Hz"],incident=pairs(a))
        outgoing = port_receiver.solve(**dict(request,lines=[trial]))["lines"][0]["outgoing"]
        a = src+r@np.array([complex(*v) for v in outgoing])
    np.testing.assert_allclose(check["incident"],pairs(a),atol=1e-16)
    assert abs(check["source_power"]+check["source_cross_power"]-check["net_load_power"]-check["net_device_power"])<1e-18
    assert abs(line["balance_W"])<1e-15
    assert abs(check["window_delta_W"]["spot"])>1e-8
    print(check["window_delta_W"],line["absorbed_W"])
load["samples"].pop()
partial = port_receiver.feedback(**job)
assert partial["status"]=="partial" and partial["loaded_lines"] is None
assert partial["checks"][1]["status"]=="missing_load"
for model in (load,report):
    model["samples"][0]["S"] = pairs(np.eye(2))
assert port_receiver.feedback(**job)["checks"][0]["status"]=="unresolved_return"
load["samples"][0]["S"] = pairs(np.eye(2)*1.1)
with np.testing.assert_raises_regex(ValueError,"passive"):
    port_receiver.feedback(**job)
