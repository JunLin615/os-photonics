"""Elastic impact, slip, native mode switches and moving two-material heat."""
import json
import subprocess
import sys

import numpy as np
from scipy.integrate import solve_ivp

from os_photonics import hybrid_impact as model


def check(state,key):
    residual = state["drive_work_J"]-sum(state[k] for k in (
        "kinetic_change_J","spring_change_J","damper_J","contact_change_J",key))
    assert abs(residual)<1e-28


# One body crosses a clearance, rebounds, and leaves. Integrate the ODE
# separately, including dissipated energy as a third state variable.
def rhs(t,y):
    x,v,_ = y
    f = max(0.,x-.25)*4
    drag = .4*f*max(0.,v)
    return v,-f-drag,v*drag


ref = solve_ivp(rhs,(0,2.5),[0,1,0],rtol=1e-11,atol=1e-13).y[:,-1]
base = dict(mass_kg=1.,spring_N_m=0.,damping_Ns_m=0.,force_N=0.)
errors = []
for count in (25,100,400):
    x,v,E = 0.,1.,0.
    for _ in range(count):
        a = model.impact(**base,duration_s=2.5/count,free_gap_m=[.25-x],
            compliance_m_N=[[.25]],gap_slopes=[-1.],loss_s_m=.4,tolerance_m=1e-13,
            x_m=x,velocity_m_s=v)
        x,v = a["x_m"],a["velocity_m_s"]
        E += a["impact_J"]
    assert x<.25 and v<0 and abs(.5*v*v+E-.5)<1e-12
    errors.append(float(np.max(abs([x,v,E]-ref))))
print("impact errors",errors)
assert errors[0]>errors[1]>errors[2] and errors[2]<1e-4

for sign in (-1,1):
    a = model.shear(**base,duration_s=1.,x_m=0.,velocity_m_s=sign,
                    extension_m=[0.],stiffness_N_m=[1.],limit_N=[.5])
    assert a["extension_m"]==[sign*.5]
    assert abs(a["friction_J"]-.5*(abs(a["x_m"])-.5))<1e-14
    b = model.shear(**base,duration_s=1.,x_m=0.,velocity_m_s=0.,
                    extension_m=a["extension_m"],stiffness_N_m=[1.],limit_N=[0.])
    assert b["friction_J"]==.125 and b["contact_change_J"]==-.125

# Translate pure phases half a cell. CT in cell 1 receives contributions
# from a hot, high-capacity cell and from the cold cell itself.
r = model.transport(grid=dict(shape=[2,1,1],spacing_m=[1.,1.,1.]),
    displacement_m=[[.5,0.]],temperature_K=[400.,300.],inlet_K=200.,
    materials=[dict(fraction=[1.,0.],capacity_J_m3K=3.,k_W_mK=2.,inlet_fraction=0.),
               dict(fraction=[0.,1.],capacity_J_m3K=1.,k_W_mK=4.,inlet_fraction=1.)])
assert r["temperature_K"]==[350.,375.] and r["k_W_mK"]==[3.,3.]
assert r["ledger"][1]["unmapped_J"]==150. and r["inlet_J"]==100.

case = model.example()
cli = [sys.executable,"-BI","-m","os_photonics.hybrid_impact"]
result = json.loads(subprocess.check_output(cli,input=json.dumps(case).encode()))
assert result["status"]=="computed"
steps = result["steps"]
assert len(steps)==3
for i,s in enumerate(steps):
    p = next(p for p in s["port_power"] if p["frequency_Hz"]=="330000000000000")
    assert p["native_counts"]==([4,4] if i==0 else [2,4])
    if i==1:
        assert p["count_delta"]==[-2,0]
    for row in s["port_power"]:
        total = sum(row[k] for k in ("retained_W","other_guided_W","absorbed_W","net_escape_W"))
        assert abs(total-row["incident_W"])<1e-12
    print(s["time_s"],s["normal_mount"]["x_m"],p,sum(s["mapping"]["covered_heat_W"]))
    if i==2:
        break
    a,b = s["normal"],s["motion"]
    assert abs(a["start_J"]-s["contact_potential_J"])<1e-28
    after = steps[i+1]
    assert abs(after["contact_potential_J"]-after["reload_change_J"]
               -a["start_J"]-a["contact_change_J"])<1e-28
    print("reload",after["reload_change_J"])
    check(a,"impact_J")
    check(b,"friction_J")
    loss = a["impact_J"]+b["friction_J"]
    assert abs(sum(s["contact_cell_J"])+s["unmapped_contact_J"]-loss)<1e-28
    print("impact, shear, outgoing",a["impact_J"],b["friction_J"],s["transport"]["unmapped_J"])
    assert all(abs(item["balance_J"])<1e-25 for item in s["transport"]["ledger"])
    assert steps[i+1]["capacity_J_K"]==s["transport"]["capacity_J_K"]!=s["capacity_J_K"]
assert sum(s["normal"]["impact_J"] for s in steps[:-1])>0
assert sum(s["motion"]["friction_J"] for s in steps[:-1])>0
case["receiver"]["lines"][0]["frequency_Hz"]="195e12"
bad = model.solve(**case)
assert bad["status"]=="incomplete" and not bad["steps"]
assert bad["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
assert sum(bad["attempt"]["mapping"]["covered_heat_W"])>0
