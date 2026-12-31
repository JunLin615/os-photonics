"""Synthetic distributed mechanics, native H transport and coupled guide energy."""
import json
import subprocess
import sys

import numpy as np
from scipy.linalg import expm
from os_photonics import hybrid_inertia as model


# Independent exact transition for a non-proportional damper and a preloaded
# linear interface. Verify the entire orbit stays on the closed branch.
m = np.diag([1.,2.])
K = np.array([[3.,-1.],[-1.,2.]])
D = np.diag([.1,.2])
A = np.array([[-1.,1.]])
S = K+4*A.T@A
Z = np.zeros_like(K)
L = np.block([[Z,np.eye(2)],[-np.linalg.solve(m,S),-np.linalg.solve(m,D)]])
y0 = np.array([.03,-.02,.1,.2])
ref = expm(L)@y0
errors = []
for count in (10,20,40):
    x,v = y0[:2],y0[2:]
    for j in range(count):
        gap = -1+A@x
        assert gap[0]<0
        step = model.advance(mass_kg=m.diagonal(),stiffness_N_m=K,damping_Ns_m=D,x_m=x,
            velocity_m_s=v,duration_s=1/count,force_N=[4.,-4.],free_gap_m=gap,
            compliance_m_N=[[.25]],gap_slopes=A,loss_s_m=0.,tolerance_m=1e-12)
        assert abs(step["balance_J"])<1e-13
        x,v = np.array(step["x_m"]),np.array(step["velocity_m_s"])
    errors.append(float(max(abs(np.r_[x,v]-ref))))
print("closed trajectory errors",errors)
assert errors[0]>3.8*errors[1]>3.8**2*errors[2]

def pairs(a):
    return np.stack([a.real,a.imag],axis=-1).tolist()


# Simultaneous change of phase, orientation and dimension. A lost component
# has no successor. An orthogonal new state has no phase reference.
a = np.eye(3,dtype=complex)
b = np.array([[1j,1,0],[1,1j,0]])/2**.5
link = model.follow(before_H=pairs(a),after_H=pairs(b),min_cosine=.95)
assert link["rank"]==2 and link["unmatched_before"]==1
np.testing.assert_allclose(np.array(link["after_from_before"])@[1,1j],b.conj(),atol=1e-14)
assert model.follow(before_H=pairs(a[:1]),after_H=pairs(a[1:]),min_cosine=.95)["rank"]==0

case = model.example()
cmd = [sys.executable,"-BI","-m","os_photonics.hybrid_inertia"]
result = json.loads(subprocess.check_output(cmd,input=json.dumps(case).encode()))
assert result["status"]=="computed"
steps = result["steps"]
assert len(steps)==3
for s,t in zip(steps,steps[1:]):
    ledger = s["ledger"]
    print(s["time_s"],s["normal"]["x_m"],s["reload"]["exchange_J"],ledger["balance_J"])
    assert len(set(s["normal"]["x_m"]))==3
    assert t["temperature_K"]==s["reload"]["temperature_K"]
    assert abs(t["contact_potential_J"]-s["reload"]["contact_potential_J"])<1e-27
    assert abs(s["reload"]["residual_J"])<=case["contact_tolerance_J"]
    assert abs(ledger["balance_J"])<1e-24
    assert abs(s["normal"]["balance_J"])<1e-26
    assert max(abs(p["balance_W"]) for p in s["port_power"])<1e-12
    assert ledger["thermal_drive_J"] and s["reload"]["exchange_J"]
    assert abs(sum(ledger["reciprocal_cell_J"])+ledger["thermal_drive_J"]+
               ledger["reference_change_J"])<1e-27
wave = next(w for w in steps[1]["wave_history"] if w["frequency_Hz"]=="330000000000000"
            and w["side"]=="left")
print("transport",wave["link"],wave["phase_rad"])
assert wave["link"]["unmatched_before"]==2 and wave["unmatched_previous_W"]>0
for s in steps:
    for p in s["port_power"]:
        total = sum(np.linalg.norm(w["outgoing_sqrt_W"])**2 for w in s["wave_history"]
                    if w["frequency_Hz"]==p["frequency_Hz"])
        assert abs(total-p["retained_W"]-p["other_guided_W"])<1e-18
case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
bad = model.solve(**case)
assert bad["status"]=="incomplete" and not bad["steps"]
assert bad["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
assert sum(bad["attempt"]["mapping"]["covered_heat_W"])>0
