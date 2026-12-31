"""Analytic cooling, insulated pulse and implicit receiver feedback."""
import math
from os_photonics.focus_loss import transient,solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(na=.8,radial=12,azimuth=12)
case.update(receivers=[dict(side="front",na=.8,jones=case["jones"])])
cold = solve(**case)
base = dict(case=case,source="synthetic clock",nodes=[{},{}],bath_K=300,
            tolerance_K=1e-10,capacity_J_K=[.001,.001])
run = transient(**base,times_s=[0,1,3],power_scale=[[2],[0]])
a,b = run["intervals"]
assert a["temperature_K"]==b["temperature_K"]
assert b["line_receiver_sqrt_W"]==[[[0.,0.]]]
assert abs(a["stored_change_J"]-2*sum(cold["absorbed_W"]))<1e-15
err = []
for n in (2,4,8):
    out = transient(**dict(base,nodes=[dict(bath_W_K=.001)]*2),
                    initial_K=[301,301],times_s=[i/n for i in range(n+1)],power_scale=[[0]]*n)
    final = out["intervals"][-1]["temperature_K"][0]
    err.append(abs(final-300-math.exp(-1)))
assert err[2]<err[1]<err[0]
base["nodes"][0].update(dn_dK=.01,expansion_K_inv=.002)
args = dict(base,times_s=[0,1,2],power_scale=[[1,1],[1,0]],case=[case,case])
hot = transient(**args)
first,last = hot["intervals"]
assert first["line_receiver_sqrt_W"][0]!=last["line_receiver_sqrt_W"][0]
assert max(abs(x["balance_J"]) for x in (first,last))<1e-12
failed = transient(**args,max_steps=1)
assert failed["failed_interval"]==0 and not failed["intervals"]
print(err,last["temperature_K"],last["balance_J"])
