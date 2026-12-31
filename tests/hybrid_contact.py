"""Installed split guide, two mean contacts and independent power and rod checks."""
import json
import subprocess
import sys
from copy import deepcopy

import numpy as np

from os_photonics import hybrid_band, hybrid_contact, hybrid_heat, port_receiver


def matrix(v):
    a = np.array(v)
    return a[...,0]+1j*a[...,1]


case = hybrid_contact.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_loop"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="converged"
first,*_,last = out["history"]
assert first["closed_layers"]==[] and first["next_closed_layers"]==[0,3]
assert last["closed_layers"]==last["next_closed_layers"]==[0,3]
assert last["returned_K"][0] is last["returned_K"][3] is None
assert last["returned_K"][2]>last["returned_K"][1]
state = out["returned"]
report = state["report"]
assert report["tables"][0]["cold_layer_indices"]==[1,2]
assert len(state["shared_solid"]["cuts"])==1
row = report["samples"][0]
S = matrix(row["S"])
np.testing.assert_allclose(S,S.T,atol=1e-11)
balance = S.conj().T @ S
for loss in [*row["absorption"],*row["lead_absorption"].values(),*row["radiation"].values()]:
    balance += matrix(loss)
np.testing.assert_allclose(balance,np.eye(4),atol=1e-11)
line, = out["output_power"]["receiver"]["lines"]
absorbed = sum(line["absorbed_W"])+sum(line["lead_absorbed_W"].values())
np.testing.assert_allclose(9e-6,sum(line["outgoing_power"])+sum(line["radiation_W"].values())+absorbed,
                           rtol=1e-11)
np.testing.assert_allclose(last["heat_W"],.5*absorbed,rtol=1e-7)
np.testing.assert_allclose(last["heat_W"],last["environment_W"],rtol=1e-11)
# Independently integrate heat currents from the insulated end, including contact jumps.
q = out["mapping"]["covered_heat_W"]
resistance = np.full(11,100e-9)
resistance[0] *= .5
resistance[[3,8]] += 1e-7
T = 330+np.cumsum(np.cumsum(q[::-1])[::-1]*resistance)/(300e-9)**2
np.testing.assert_allclose(T,out["thermal"]["temperature_K"],rtol=1e-12)
print(last,abs(S-S.T).max(),line["balance_W"])

# Use the hot, compact mapping for cooling. Rebuild each spacer at its cold index.
band,settings = hybrid_contact.partition(case["band"],case["settings"],case["axial_slices"])
cold = hybrid_band.solve(**band)
rules = {k:settings[k] for k in ("materials","lead_materials","lead_mechanics")}
def uniform(t,model=cold):
    return hybrid_heat.return_band(cold=model,current=out["report"],mapping=out["mapping"],
                                   temperature_K=[t]*11,**rules)
hot = uniform(330)
# Independent laterally restrained rods. The support at the middle splits the two pairs.
length = 499.6e-9
C = length/(84e9*(250e-9)**2)
expected = (length*.001-np.array([.35,.45])*1e-9)/C
solid = hot["shared_solid"]
np.testing.assert_allclose(solid["compliance_m_N"],C*np.eye(2),atol=1e-17)
np.testing.assert_allclose([s["compression_N"] for s in solid["stops"]],expected,rtol=1e-11)
np.testing.assert_allclose(sum(solid["contact_loads_z_N"]),0,atol=1e-19)
print(expected)
for t,closed in [(324,[0]),(300,[])]:
    other = uniform(t)
    assert other["report"]["closed_layers"]==closed
    assert other["report"]["samples"][0]["status"]=="solved"
    assert sum(v["compression_N"]>0 for v in other["shared_solid"]["stops"])==len(closed)
np.testing.assert_allclose(matrix(other["report"]["samples"][0]["S"]),
                           matrix(cold["samples"][0]["S"]),atol=1e-10)
mount = rules["lead_mechanics"]["shared"]
mount["laws"][2] = dict(mount["laws"][2],samples=mount["laws"][2]["samples"][:1])
missing = uniform(330)["report"]
assert missing["samples"][0]["status"]=="unavailable_material"
read = dict(case["receiver"],reference_planes_nm=hot["report"]["tables"][0]["reference_planes_nm"])
lost = port_receiver.heat(report=missing,heat_fraction=.5,**read)
assert lost["grids"] is None and lost["receiver"]["uncovered_incident_power"]==9e-6
invalid = deepcopy(case["axial_slices"])
invalid[1] = 3
try:
    hybrid_contact.partition(case["band"],case["settings"],invalid)
except ValueError:
    pass
else:
    raise AssertionError("cut through tetrahedra")

# A distributed bilateral spring lets one gap push the other into contact.
def spring_check():
    case = hybrid_contact.example()
    settings = case["settings"]
    shared = settings["lead_mechanics"]["shared"]
    body = shared["solid"]
    body["fixed"] = [i for i in body["fixed"] if i%3!=2 or i//12!=3]
    body["foundations"] = [dict(faces=[[8,9,11],[8,10,11]],direction=[0,0,1],stiffness_N_m3=5e16)]
    layers = case["band"]["parameters"]["layers"]
    end = dict(length_nm=250,guide=case["band"]["parameters"]["left"])
    *_,result = hybrid_contact.contact(settings["target"],[330]*11,body,300,shared["tolerance_m"],
                                      [end,*layers,end],shared["groups"],-250,shared["stops"])
    area = (250e-9)**2
    compliance = (np.diag([250e-9,749.2e-9])/84e9+np.array([[1,-1],[-1,1]])/5e16)/area
    force = np.linalg.solve(compliance,np.array([-.1,.2992])*1e-9)
    np.testing.assert_allclose(result["compliance_m_N"],compliance,rtol=1e-12)
    assert result["stops"][0]["free_gap_m"]>0 and min(force)>0
    np.testing.assert_allclose([s["compression_N"] for s in result["stops"]],force,rtol=1e-11)
    print("spring",force)


spring_check()
