"""Synthetic elastic wave, advection and delayed native mode injection."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_elastic as model

# Half a slab of cold B enters, half a slab of hot B leaves.
grid = dict(shape=[1,1,2],spacing_m=[1,1,1])
materials = [dict(fraction=[1,0],capacity_J_m3K=2,k_W_mK=1,inlet_fraction=0),
             dict(fraction=[0,1],capacity_J_m3K=1,k_W_mK=2,inlet_fraction=1)]
a = model.advect(grid=grid,materials=materials,temperature_K=[300,400],inlet_K=200,
                  stroke_m=[[0,0,.5]]*2)
np.testing.assert_allclose(a["temperature_K"],[400/1.5,500/1.5])
assert a["flow_J"]==-100 and a["balance_J"]==0
b = model.advect(grid=grid,materials=materials,temperature_K=[300,400],inlet_K=200,
                  stroke_m=[[0,0,.25],[0,0,-.25]])
assert b["flow_J"]==100 and abs(b["balance_J"])<1e-12
np.testing.assert_allclose(b["capacity_J_K"],[2.25,1.25])

case = model.example()
run = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_elastic"],
                              input=json.dumps(case).encode())
result = json.loads(run)
assert result["status"]=="computed"
steps = result["steps"]
assert len(steps)==3
for s,t in zip(steps,steps[1:]):
    print(s["ledger"])
    assert s["ledger"]["fixture_J"] and s["reload"]["geometry_work_J"]
    assert s["transport"]["flow_J"] and s["ledger"]["reciprocal_J"]
    assert s["reload"]["temperature_K"]==t["temperature_K"]
    for key in ("mechanical_balance_J","thermal_balance_J","balance_J"):
        assert abs(s["ledger"][key])<1e-24
    assert max(abs(r["balance_W"]) for r in s["port_power"])<1e-12

# Independently solve x-midpoint for the middle five-plane transverse chain.
m = case["mass_kg"][3]
h = case["intervals"][0]["duration_s"]
D = np.diff(np.eye(5),axis=0)
K = 60*np.eye(5)+50*D.T@D
F = np.array([0,3e-9,0,0,0])
v = np.array([0,0,.12,0,0])
u = np.linalg.solve(2*m*np.eye(5)/h+h*K/2,F+2*m*v/h)
np.testing.assert_allclose(np.array(steps[1]["x_m"])[3:8,0],h*u,atol=1e-22)
s = steps[1]
w = next(a for a in s["wave_history"] if a["side"]=="left" and a["frequency_Hz"]=="330000000000000")
print(w["phase_rad"],s["feedback"][1])
assert w["link"]["unmatched_before"]==2 and w["phase_rad"] is not None
assert s["feedback"][1]["lost_basis_W"]>0
previous = np.array(w["previous_in_current_sqrt_W"])@[1,1j]
raw = np.array(case["receiver"]["lines"][1]["incident"])@[1,1j]
driven = np.array(s["drive"]["lines"][1]["incident"])@[1,1j]
assert np.linalg.norm(driven-raw)>0
B = np.array(next(r for r in s["returned"]["report"]["samples"]
                   if r["frequency_Hz"]==w["frequency_Hz"])["local_from_reference"])
np.testing.assert_allclose(B[:2]@(driven-raw),complex(*case["reflection"])*previous,atol=1e-15)
case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
bad = model.solve(**case)
assert bad["status"]=="incomplete" and not bad["steps"]
assert bad["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
assert sum(bad["attempt"]["mapping"]["covered_heat_W"])>0
