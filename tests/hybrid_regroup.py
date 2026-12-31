"""Synthetic regrouping and thermal movement in a real Physics heat grid."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_band, hybrid_fiber, hybrid_loop, port_receiver
from os_photonics.utilities import guide

fiber = dict(hybrid_fiber.example(),frequencies_Hz=["194e12","130e12"],retain=[2,2])
band = hybrid_fiber.band(**fiber)
report = hybrid_band.solve(**band)
for row,count in zip(report["samples"],[6,2]):
    assert row["status"]=="solved"
    assert row["native_port_counts"]==[count,count] and row["anchor_port_counts"]==[6,6]
    assert len(row["other_guided"])==2*(count-2)
    np.testing.assert_allclose(np.array(row["local_from_reference"]).T@
                               row["local_from_reference"],np.eye(4),atol=1e-12)
    power = np.sum(np.array(row["S"])[:,0]**2)
    power += sum(np.sum(np.array(p["S"])[0]**2) for p in row["other_guided"])
    power += sum(g[0][0][0] for g in row["radiation"].values())
    print("ports",count,row["min_cosines"],power)
    assert abs(power-1)<1e-11
partial = hybrid_band.solve(**dict(band,retain=[4,4]))
assert partial["samples"][1]["status"]=="missing_matched_block"
first = partial["samples"][0]
lost = port_receiver.solve(report=partial,channels=first["channels"],source="synthetic",
    reference_planes_nm=first["reference_planes_nm"],phase="exp(-iwt)",power_unit="W",
    lines=[dict(frequency_Hz="130e12",incident=[[1,0]]+[[0,0]]*7)])
assert lost["uncovered_incident_power"]==1

case = guide("hybrid_loop")["example"]
case["physics_source"] = "OS Physics 7a04e59"
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750],
            exterior_leads={s:dict(k_core=.02,shape=[2,1,2],nodes=12) for s in ("left","right")})
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
settings.pop("mechanics")
settings.update(lead_materials={s:settings["materials"][0] for s in ("left","right")},
                lead_expansion_per_K={s:[2e-5,1e-5,3e-5] for s in ("left","right")})
settings["target"].update(origin_m=[-150e-9,-150e-9,-300e-9],shape=[1,1,11],spacing_m=[300e-9,300e-9,100e-9])
out = json.loads(subprocess.check_output(
    [sys.executable,"-BI","-m","os_photonics.hybrid_loop"],input=json.dumps(case).encode()))
assert out["status"]=="converged",out["status"]
state = out["returned"]
table = state["report"]["tables"][0]
planes = table["exterior_planes_nm"]
print("hot planes",planes,state["lead_K"])
assert planes[0]<-250 and planes[1]>750
for i,side in enumerate(("left","right")):
    t = state["lead_K"][side]["core"]-300
    guide_hot = table["exterior_leads"][side]["guide"]
    np.testing.assert_allclose(guide_hot["core_nm"],250*(1+np.array([2e-5,1e-5])*t),rtol=1e-12)
    np.testing.assert_allclose(abs(planes[i]-500*i),250*(1+3e-5*t),rtol=1e-12)
q = np.asarray(out["mapping"]["covered_heat_W"])
flux = np.cumsum(q[::-1])[::-1]
flux[0] *= .5
np.testing.assert_allclose(out["thermal"]["temperature_K"],300+np.cumsum(flux)*100e-9/(300e-9)**2,rtol=1e-12)
settings["follow_exit"] = False
assert hybrid_loop.solve(**case)["status"]=="moved_exit"
