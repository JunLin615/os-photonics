"""Analytic asynchronous shutters on a DC source with transient RC readout."""
import json
import subprocess
import sys
from math import exp
import numpy as np
from os_photonics import workflow, film_lots

bank = {}
picks = {}
for i, key in enumerate(("a","b")):
    bank[key] = dict(dark_A=.1, calibration=key,
        comb=dict(source="synthetic",plane="P",phase_rad=[0.],wavelengths_nm=[550],
                  responsivity_A_W=[.5],electronics=dict(initial_A=.3,tau_s=.4)))
    picks[key] = dict(gate_s=[.2+i,.6+i],weight=(-1)**i,analyzers=[[[.6,0]]])
row = dict(trigger="shared",gate_s=[.2,.8],detector=dict(contacts=picks,plane="P"))
tap = dict(matrix=[[[0,0]],[[1,0]]],delay_s=.1)
result = dict(comb=dict(windows=[dict(modes=[0])]*2,comb=[dict(wavelength_nm=550,taps=[tap])]),
              history=[dict(time_s=2.,bench=dict(emitted=[[1.,0],[0.,0]]))])
settings = dict(shared=dict(delay_s=.1,rate=1.1),a=dict(scale=1.2),b=dict(tau_shift_s=.1))
answer = film_lots._contacts(result,dict(comb=dict(contacts=bank)),row,{},settings)
expected = 0.
for i,key in enumerate(bank):
    tau = .4+.1*i
    steady = .1+.5*.36*(1.2 if not i else 1.)
    a,b = [1.1*t+.1 for t in picks[key]["gate_s"]]
    expected += (-1)**i*(steady*(b-a)+(.1+.2*exp(-.1/tau)-steady)*tau*(exp((.1-a)/tau)-exp((.1-b)/tau)))
np.testing.assert_allclose(answer["charge_C"],expected,rtol=1e-12)
np.testing.assert_allclose(answer["current_A"],expected/.6,rtol=1e-12)
print("analytic",expected)

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","timing"])
spec = json.loads(raw)
report = json.loads(subprocess.check_output(cmd,input=raw))["results"]["study"]
assert report["status"] == "midpoint_mismatch"
assert report["posterior"][2][1] < 1.
assert report["joint"]["blind"]["check"] == "inside"
print(report["posterior"], report["bands"]["late"]["charge_C"],
      report["tables"]["late"]["midpoint_delta_A"])
spec["steps"][-1]["arguments"]["records"][-1]["interval_A"] = [-1.,0.]
other = workflow.solve(**spec)["results"]["study"]
assert other["joint"]["blind"]["check"] == "outside"
for key in ("cells","posterior","tables"):
    assert other[key] == report[key]

# Jitter acts on both shutters before signed summation. Each exponential
# transient scales by exp(-offset/tau) while the DC term is unchanged.
offsets = [-.02,.04]
prob = [.25,.75]
dist = dict(source="synthetic",offsets_s=offsets,probabilities=prob)
trial = film_lots._contacts(result,dict(comb=dict(contacts=bank)),dict(row,jitter=dist),{},settings)
charges = []
for shift in offsets:
    q = 0.
    for i,key in enumerate(bank):
        tau = .4+.1*i
        steady = .1+.5*.36*(1.2 if not i else 1.)
        a,b = [1.1*t+.1+shift for t in picks[key]["gate_s"]]
        q += (-1)**i*(steady*(b-a)+(.1+.2*exp(-.1/tau)-steady)*tau*(exp((.1-a)/tau)-exp((.1-b)/tau)))
    charges.append(q)
np.testing.assert_allclose([trial["charge_C"],trial["sigma_C"]],
    [np.dot(prob,charges),np.sqrt(prob[0]*prob[1])*abs(charges[1]-charges[0])],rtol=1e-11)
spec = workflow.example("jitter")
report = workflow.solve(**spec)["results"]["study"]
assert report["joint"]["blind"]["check"]=="inside"
spec["steps"][-1]["arguments"]["records"][-1]["interval_A"] = [-1.,0.]
other = workflow.solve(**spec)["results"]["study"]
assert other["joint"]["blind"]["check"]=="outside"
for key in ("posterior","tables","cells"):
    assert report[key]==other[key]
print(report["status"], report["tables"]["late"]["comb_nodes"][0]["sigma_C"])
