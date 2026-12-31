"""Two independent solves using different complex analyzer bases."""
import json
import numpy as np
from os_photonics import hybrid_band, port_receiver
from os_photonics.utilities import guide

case = guide("hybrid_band")["example"]
case.update(save_traces=True,frequencies_Hz=["193e12","193.5e12","194e12"])
case["parameters"]["layers"] = [dict(guide=dict(case["parameters"]["left"],center_nm=[35,25]),
                                      length_nm=300,k_core=.01)]
def run(**kw):
    return json.loads(json.dumps(hybrid_band.solve(**dict(case,**kw)),allow_nan=False))
reference = run()
t = 2**-.5
waves = dict(left=[[[t,0],[0,t]],[[0,t],[t,0]]],right=[[0,1],[-1,0]])
other = run(project_waves=waves,source="synthetic analyzers")
fit = hybrid_band.register(report=other,reference=reference,tolerance=1e-10)
print(fit["checks"])
assert fit["status"]=="matched"
request = dict(source="probe",channels=reference["samples"][0]["channels"],
               reference_planes_nm=[0,0,300,300],phase="exp(-iwt)",power_unit="W",
               lines=[dict(frequency_Hz=f,incident=[[1,0],[0,.5],[.2,.3],[0,0]])
                      for f in ["193e12","193.25e12","194e12"]],
               knots_Hz=["193e12","194e12"],max_step_Hz="1e12",tolerance=.05)
base = port_receiver.interpolate(report=reference,**request)
mapped = port_receiver.interpolate(report=other,gauges=fit["gauges"],**request)
assert base["status"]==mapped["status"]=="computed"
delta = np.max(np.abs(np.subtract([x["outgoing"] for x in base["lines"]],
                                   [x["outgoing"] for x in mapped["lines"]])))
print(delta,base["output_power"])
assert delta<1e-10
other["samples"][0]["aligned_H"][0] = (np.asarray(other["samples"][0]["aligned_H"][0])*2).tolist()
bad = hybrid_band.register(report=other,reference=reference,tolerance=.01)
assert bad["gauges"] is None and bad["checks"][0]["status"]=="trace_mismatch"
reference["samples"].pop()
bad = hybrid_band.register(report=other,reference=reference,tolerance=.01)
assert bad["checks"][-1]["status"]=="missing_reference"
