"""Synthetic mass loading, power-wave delay and open contact checks."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_flow as model


case = model.example()
# A dry mass of 1 and mass 2 of liquid move at 3. Half the liquid
# leaves, replaced by mass 1 moving at -3. Final velocity = 1.
loop = model._Loop(case,case["delay_s"],[.1],1.)
loop.shape = (1,1,1)
loop.base = np.array([1.])
loop.velocity = np.array([[3.,0.,0.]])
loop.volume = 1.
moved = model.elastic.advect(grid=dict(shape=[1]*3,spacing_m=[1]*3),
    materials=[dict(density_kg_m3=2.,inlet_m_s=[-3,0,0],fraction=[1],
                    capacity_J_m3K=2.,k_W_mK=1.,inlet_fraction=1.)],
    temperature_K=[300.],stroke_m=[[.5,0,0]],inlet_K=300.,_momentum=loop)
assert loop.equilibrate(moved)==(0.,12.)
assert moved["temperature_K"]==[306.]
np.testing.assert_allclose(loop.velocity,[[1,0,0]])
assert model.solve(**dict(case,delay_s=7e-11))["status"]=="unresolved_delay"

# A unit compressive spring opens as two unit masses separate. The
# tangential channel must return precisely minus its work as heat.
D = np.eye(2)
shear = loop.contact(D,[dict(nodes=[{}])])
for gap,speed in [(-.1,.5),(.1,-.5)]:
    z = model.elastic.chain.advance(mass_kg=[1]*6,stiffness_N_m=np.zeros((6,6)),
        damping_Ns_m=np.zeros((6,6)),x_m=[0]*6,velocity_m_s=[0,0,0,1,0,speed],
        force_N=[0]*6,duration_s=.5,free_gap_m=[gap],compliance_m_N=[[1.]],
        gap_slopes=[[0,0,-1,0,0,1]],loss_s_m=0.,tolerance_m=1e-12,**shear)
    assert (z["compression_N"][0]>0)==(gap>0)
    assert z["friction_J"]>0 and abs(z["balance_J"])<1e-12
    np.testing.assert_allclose(z["friction_J"],-np.dot(z["shear_N"],z["dx_m"]))

run = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_flow"],
                              input=json.dumps(case).encode())
r = json.loads(run)
assert r["status"]=="computed"
a,b,c,d = r["steps"]
assert not a["flight"]["arriving_J"] and not b["flight"]["arriving_J"]
assert c["flight"]["arriving_J"]==a["flight"]["launch_J"]
assert len(r["pending"])==2
for s,t in zip([a,b,c],[b,c,d]):
    print(s["ledger"],s["flight"])
    np.testing.assert_allclose(s["transport"]["mass_kg"],t["mixture"]["mass_kg"],rtol=1e-14)
    assert s["ledger"]["mixing_J"]>0 and s["ledger"]["friction_J"]>0
    assert s["motion"]["stop_loss_J"][1]==0
    assert abs(s["ledger"]["combined_balance_J"])<1e-24
    assert abs(s["flight"]["balance_J"])<1e-24
    assert s["mixture"]["sections"]!=t["mixture"]["sections"]
assert c["feedback"][1]["lost_basis_W"]>0
assert c["flight"]["modulation_J"]>0
w = next(v for v in c["wave_history"] if v["side"]=="left" and v["frequency_Hz"]=="330000000000000")
assert w["link"]["unmatched_before"]==2
arrival = np.array(w["previous_in_current_sqrt_W"])@[1,1j]
B = np.array(next(x for x in c["returned"]["report"]["samples"]
                  if x["frequency_Hz"]==w["frequency_Hz"])["local_from_reference"])
injected = np.array(c["feedback"][1]["return_sqrt_W"])@[1,1j]
gain = complex(*case["reflection"])*complex(*case["intervals"][2]["modulation"])
np.testing.assert_allclose(B[:2]@injected,gain*arrival,atol=1e-15)
case["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
bad = model.solve(**case)
assert bad["status"]=="incomplete" and bad["attempt"]["mapping"]["uncovered_incident_W"]==9e-6
assert sum(bad["attempt"]["mapping"]["covered_heat_W"])>0
