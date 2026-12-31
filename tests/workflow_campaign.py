"""Two acquired repeats followed by a delayed two-zone production prediction."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import workflow, space_feedback

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(cmd+["--example","campaign"])
job = json.loads(raw)
assert job==workflow.example("campaign")
out = json.loads(subprocess.check_output(cmd,input=raw))["results"]
assert len(out["paths"]["rear"])==2 and out["paths"]["truncated"]
study = out["study"]
assert study["spent"]==3
assert [r.get("acquired") for r in study["history"]]==["i1","r2",None]
report = study["report"]
assert report["status"]=="conditional"
band = report["bands"]["assembled"]
inputs = job["steps"][-1]["arguments"]["study"]
case = inputs["exposures"]["assembled"]
channels = job["steps"][1]["arguments"]["channels"]
windows = [dict(modes=c[k]) for c in channels for k in ("launch","collect")]
bench = dict(comb=out["channels"],windows=windows)
# The injected point is not a surrogate vertex. Independently reconstruct
# propagation on both paths at each frequency and integrate detector power.
film = dict(case["film"],**inputs["lots"]["A"]["center"])
trajectory = space_feedback.solve(film=film,**dict(case["feedback"],bench=bench))
assert trajectory["status"]=="converged"
history = trajectory["history"]
times = [h["time_s"] for h in history]
emitted = np.asarray([h["bench"]["emitted"] for h in history])@[1,1j]
a,b = inputs["records"][-1]["gate_s"]
t = a+(b-a)*(np.arange(100000)+.5)/100000
amplitude = np.zeros_like(t,complex)
for i,(wave,response) in enumerate(zip((600,603),(2,.5))):
    n = 1200/wave
    r = (n-1)/(n+1)
    for order in (1,3):
        delay = (.048+.012*order*2*n)/299792458000.
        phase = 2*np.pi*(.048+.012*order*n-299792458000.*t)*1e6/wave
        field = np.interp(t-delay,times,emitted[:,4*i])
        field[t<delay] = 0
        amplitude += (.8*(-1j)**i*(1-r*r)*r**(order-1)*np.sqrt(response)
                      *np.exp(1j*(phase+.8*i))*field)
charge = (np.mean(abs(amplitude)**2)+1e-7)*(b-a)
print("raw C",band["charge_C"],charge,"midpoint A",report["tables"]["assembled"]["midpoint_delta_A"])
assert band["charge_C"][0]<charge<band["charge_C"][1]
