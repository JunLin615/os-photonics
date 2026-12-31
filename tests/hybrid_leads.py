"""Mounted leads, lateral escape and a synthetic 4-to-2 thermal port change."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_band, hybrid_heat, hybrid_leads, port_receiver


def matrix(pairs):
    a = np.asarray(pairs)
    return a[...,0]+1j*a[...,1]


case = hybrid_leads.example()
out = json.loads(subprocess.check_output(
    [sys.executable,"-BI","-m","os_photonics.hybrid_loop"],input=json.dumps(case).encode()))
assert out["status"]=="converged"
last = out["history"][-1]
print(last)
assert last["grid_delta_K"]<=case["settings"]["tolerance_K"]
state = out["returned"]
table = state["report"]["tables"][0]
line = out["output_power"]["receiver"]["lines"][0]
print(table["exterior_planes_nm"],line)
assert line["radiation_W"]["gap1"]>0 and line["radiation_W"]["gap3"]>0
assert abs(line["balance_W"])<1e-16 and line["absorbed_W"][::2]==[0,0]
assert table["exterior_planes_nm"][0]<-250 and table["exterior_planes_nm"][1]>950
# Independently integrate a 1D resistance chain from the cold face.
q = np.array(out["mapping"]["covered_heat_W"])
flux = np.cumsum(q[::-1])[::-1]
flux[0] *= .5
temperatures = 300+np.cumsum(flux)*100e-9/(300e-9)**2
np.testing.assert_allclose(out["thermal"]["temperature_K"],temperatures,rtol=1e-12)
for i,weights in [(0,[0,0,0,1]),(2,[0]*8+[1/6,5/6])]:
    mean = np.dot(weights,temperatures[:len(weights)])
    np.testing.assert_allclose(state["mean_K"][i],mean,rtol=1e-12)
    g = table["parameters"]["layers"][i]["guide"]
    assert g["n_core"]==g["n_clad"]
    np.testing.assert_allclose(g["n_core"],1+.001*(mean-300))
# Include all off-diagonal products in the independent optical balance.
row = state["report"]["samples"][0]
S = matrix(row["S"])
gram = S.conj().T @ S
for form in [*row["lead_absorption"].values(),*row["radiation"].values(),*row["absorption"]]:
    gram += matrix(form)
np.testing.assert_allclose(gram,np.eye(4),atol=1e-11)
# Reverse all stations on the undeformed structure.
band,settings,drive = [case[k] for k in ("band","settings","receiver")]
params = band["parameters"]
forward = hybrid_band.solve(**band)["samples"][0]
reverse = hybrid_band.solve(**dict(band,parameters=dict(params,layers=params["layers"][::-1])))["samples"][0]
np.testing.assert_allclose(matrix(forward["S"])[:2,2:],matrix(reverse["S"])[:2,2:].T,atol=1e-11)
np.testing.assert_allclose(matrix(forward["radiation"]["gap1"]),
                           np.roll(matrix(reverse["radiation"]["gap3"]),[2,2],axis=[0,1]),atol=1e-11)

# A deliberately large synthetic dn/dT forces a change in guided dimension.
for side in ("left","right"):
    params[side] = dict(params[side],core_nm=[350,350])
    mount = settings["lead_mechanics"][side]
    for point in mount["solid"]["nodes_m"]:
        point[:2] = [q*1.4 for q in point[:2]]
    settings["lead_materials"][side]["dn_dK"] = -.68/30
settings["target"].update(origin_m=[-200e-9,-200e-9,-300e-9],spacing_m=[400e-9,400e-9,100e-9])
band.update(subspaces=[[2,2],[2,2]])
cold = hybrid_band.solve(**band)
assert cold["samples"][0]["native_port_counts"]==[4,4]
mapping = hybrid_heat.assemble(report=cold,heat_fraction=.5,target=settings["target"],
                               keep_weights=True,include_leads=True,**drive)
assert mapping["status"]=="mapped"
rules = {k:settings[k] for k in ("materials","lead_materials","lead_mechanics")}
hot = hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=[330.]*13,**rules)
row = hot["report"]["samples"][0]
assert row["status"]=="solved" and row["native_port_counts"]==[2,2]
print(row["min_cosines"])
assert row["cold_aligned_H"]==cold["samples"][0]["aligned_H"]
for side,record in hot["lead_solids"].items():
    # Zero transverse strains and no axial traction in a uniformly heated bar.
    field = record["projection"]["fields"][0]
    free,nu,E = 30*2e-5,.25,70e9
    axial = free*(1+nu)/(1-nu)
    np.testing.assert_allclose(field["total"],np.diag([0,0,axial]),atol=1e-15)
    np.testing.assert_allclose(field["stress_Pa"][:3],[-E*free/(1-nu)]*2+[0],atol=1e-6)
    assert hot["report"]["tables"][0]["parameters"][side]["n_core"]==2.8
for item in row["materials"]:
    if item["field"]=="photoelastic":
        coeff = .1+.1*(row["wavelength_nm"]-1540)/20
        np.testing.assert_allclose(item["sample"]["delta_B"],coeff*np.diag([-free,-free,axial-free]),atol=1e-15)
assert len([v for v in row["materials"] if v["field"]=="photoelastic"])==2
read = dict(drive,reference_planes_nm=row["reference_planes_nm"])
power = port_receiver.heat(report=hot["report"],heat_fraction=.5,**read)
assert abs(power["receiver"]["lines"][0]["balance_W"])<1e-16
# A tighter user overlap criterion leaves the whole line explicitly uncovered.
missing = hybrid_heat.return_band(cold=dict(cold,min_overlap=.99),mapping=mapping,
                                  temperature_K=[330.]*13,**rules)
assert missing["report"]["samples"][0]["status"]=="missing_matched_block"
lost = port_receiver.heat(report=missing["report"],heat_fraction=.5,**read)
assert lost["grids"] is None and lost["receiver"]["uncovered_incident_power"]==9e-6
with np.testing.assert_raises_regex(ValueError,"transparent"):
    rules["materials"][0]["dk_dK"] = .01
    hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=[330.]*13,**rules)
