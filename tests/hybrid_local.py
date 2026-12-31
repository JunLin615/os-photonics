"""Synthetic lead partitions, local release, thermal fluxes and complex power."""
import json
import subprocess
import sys

import numpy as np

from os_photonics import hybrid_local, hybrid_contact


def matrix(v):
    a = np.array(v)
    return a[...,0]+1j*a[...,1]


case = hybrid_local.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_local"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="converged" and out["bench_offset_nm"]==-125
assert len(out["steps"])==3
prior = []
for step,count in zip(out["steps"],[8,2,0]):
    first,*_,last = step["history"]
    assert first["active_nodes"]==prior
    prior = last["next_active_nodes"]
    assert len(prior)==count and prior==last["active_nodes"]
    result = step["returned"]
    solid = result["shared_solid"]
    assert len(solid["cuts"])==3
    assert abs(sum(solid["contact_loads_z_N"]))<1e-19
    stops = solid["stops"]
    nodes = [node for s in stops for node in s["nodes"]]
    assert min(v["residual_gap_m"] for v in nodes)>=-1e-18
    assert max(abs(v["compression_N"]*v["residual_gap_m"]) for v in nodes)<1e-24
    report = result["report"]
    assert report["closed_layers"]==([1,4] if count==8 else [])
    layers = report["tables"][0]["parameters"]["layers"]
    assert abs(layers[0]["guide"]["center_nm"][0])>1e-5
    row, = report["samples"]
    S = matrix(row["S"])
    np.testing.assert_allclose(S,S.T,atol=1e-11)
    balance = S.conj().T @ S
    for loss in [*row["absorption"],*row["lead_absorption"].values(),*row["radiation"].values()]:
        balance += matrix(loss)
    np.testing.assert_allclose(balance,np.eye(4),atol=1e-11)
    line, = step["output_power"]["receiver"]["lines"]
    absorbed = sum(line["absorbed_W"])+sum(line["lead_absorbed_W"].values())
    np.testing.assert_allclose(9e-6,sum(line["outgoing_power"])+sum(line["radiation_W"].values())+absorbed,
                               rtol=1e-11)
    np.testing.assert_allclose(last["heat_W"],.5*absorbed,rtol=1e-7)
    # Recover closed area from parallel conductances. Integrate each interface
    # current independently from all the sources downstream of the cut.
    T = np.array(step["thermal"]["temperature_K"])
    q = np.array(step["mapping"]["covered_heat_W"])
    area = (150e-9)**2
    for stop,face in zip(step["report"]["local_stops"],[3,8]):
        links = [r for r in step["mapping"]["contacts"] if r[1]//4==face]
        current = sum(area*(T[j]-T[i])/(1e-7+r) for i,j,r in links)
        np.testing.assert_allclose(current,q[face*4:].sum(),rtol=1e-10)
        closed_area = sum(area*(1/(1e-7+r)-1/6e-7)/(1/2e-7-1/6e-7) for i,j,r in links)
        np.testing.assert_allclose(closed_area,sum(v["area_m2"] for v in stop["nodes"] if v["closed"]),
                                   atol=1e-26)
    print(count,last["heat_W"],line["balance_W"],abs(S-S.T).max())

# Laterally constrained unloaded rods recover uniform analytical pressure
# even though the paired nodal control areas differ by a factor of two.
del case["baths"],case["physics_source"]
project = hybrid_local.partition(**case)
settings = project["settings"]
shared = settings["lead_mechanics"]["shared"]
body = shared["solid"]
del body["loads_N"]
body["fixed"] = [i for i in range(108) if i%3!=2 or i//12 in (0,4,8)]
p = project["band"]["parameters"]
end = dict(length_nm=125,guide=p["left"])
*_,check = hybrid_contact.contact(settings["target"],[330]*44,body,300,1e-18,
                                 [end,*p["layers"],end],shared["groups"],-125,shared["stops"])
for s,d in zip(check["stops"],[.35,.45]):
    expected = 84e9*(.001-d/499.6)
    np.testing.assert_allclose([v["pressure_Pa"] for v in s["nodes"]],expected,rtol=1e-10)

# The inner lead law is missing at the incident line. Retain uncovered power.
from os_photonics import hybrid_band, hybrid_heat, port_receiver
shared["laws"][1] = dict(shared["laws"][1],samples=shared["laws"][1]["samples"][:1])
cold = hybrid_band.solve(**project["band"])
missing = hybrid_heat.return_band(cold=cold,current=step["report"],mapping=step["mapping"],
                                 temperature_K=[330]*44,materials=settings["materials"],
                                 lead_materials=settings["lead_materials"],
                                 lead_mechanics=settings["lead_mechanics"])["report"]
assert missing["samples"][0]["status"]=="unavailable_material"
drive = step["output_drive"]
lost = port_receiver.heat(report=missing,heat_fraction=.5,**drive)
assert lost["grids"] is None and lost["receiver"]["uncovered_incident_power"]==9e-6
