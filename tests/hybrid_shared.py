"""Bonded leads and two transparent spacers, synthetic linear elasticity."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_shared, hybrid_band, hybrid_heat, port_receiver


def matrix(v):
    a = np.asarray(v)
    return a[...,0]+1j*a[...,1]


case = hybrid_shared.example()
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_loop"],
                                         input=json.dumps(case).encode()))
assert out["status"]=="converged"
last = out["history"][-1]
assert last["grid_delta_K"]<=case["settings"]["tolerance_K"]
np.testing.assert_allclose(last["heat_W"],last["environment_W"],rtol=1e-11)
q = out["mapping"]["covered_heat_W"]
flux = np.cumsum(q[::-1])[::-1]
flux[0] *= .5
np.testing.assert_allclose(out["thermal"]["temperature_K"],
                           300+np.cumsum(flux)*100e-9/(300e-9)**2,rtol=1e-12)
state = out["returned"]
solid = state["shared_solid"]
planes = solid["bench_planes_nm"]
reactions = np.array(solid["mechanical"]["reaction_N"])
print(last,planes)
np.testing.assert_allclose(reactions.sum(axis=0),0,atol=1e-19)
assert abs(reactions[:4,2].sum())>1e-8
for cut in solid["cuts"]:
    np.testing.assert_allclose(cut["left_N"][2],-reactions[:4,2].sum(),atol=1e-19)
    np.testing.assert_allclose(cut["joint_load_N"],reactions[cut["nodes"]].sum(axis=0),atol=1e-19)
    np.testing.assert_allclose(np.add(cut["left_nodal_N"],cut["right_nodal_N"]),
                               reactions[cut["nodes"]],atol=1e-19)
hot = state["report"]
table = hot["tables"][0]
np.testing.assert_allclose(table["exterior_planes_nm"],np.array([planes[0],planes[-1]])-planes[1])
lengths = [t["length_nm"] for t in table["parameters"]["layers"]]
np.testing.assert_allclose(lengths,np.diff(planes)[1:-1])
assert lengths[0]<80 and lengths[2]>120 and table["bench_origin_nm"]==planes[1]<0
contact, = hybrid_heat.register_contacts(case["settings"]["target"],hot,[dict(boundary=0,max_shift_m=1e-9)])
assert contact["physical_z_m"]==planes[1]*1e-9 and contact["face"]==3
power = out["output_power"]
grids = [power["lead_grids"]["left"],*power["grids"],power["lead_grids"]["right"]]
np.testing.assert_allclose([g["origin_m"][2] for g in grids],np.array(planes[:-1])*1e-9,atol=1e-21)
line = power["receiver"]["lines"][0]
assert abs(line["balance_W"])<1e-16 and line["absorbed_W"][::2]==[0,0]
assert min(line["radiation_W"][key] for key in ("gap1","gap3"))>0
row = hot["samples"][0]
S = matrix(row["S"])
np.testing.assert_allclose(S,S.T,atol=1e-11)
balance = S.conj().T @ S
for loss in [*row["absorption"],*row["lead_absorption"].values(),*row["radiation"].values()]:
    balance += matrix(loss)
np.testing.assert_allclose(balance,np.eye(4),atol=1e-11)
print(line,abs(S-S.T).max())
assert len([v for v in row["materials"] if v["field"]=="photoelastic"])==3

# Uniform 330 K. Independent constrained series solution, with both ends fixed.
band,settings,drive = [case[k] for k in ("band","settings","receiver")]
params = band["parameters"]
for guide in [params["left"],params["right"],*[t["guide"] for t in params["layers"]]]:
    guide.update(core_nm=[350,350])
for law in settings["lead_materials"].values():
    law["dn_dK"] = -.68/30
mount = settings["lead_mechanics"]["shared"]
for node in mount["solid"]["nodes_m"]:
    node[:2] = [v*1.4 for v in node[:2]]
settings["target"].update(origin_m=[-200e-9,-200e-9,-300e-9],spacing_m=[400e-9,400e-9,100e-9])
band.update(subspaces=[[2,2],[2,2]])
cold = hybrid_band.solve(**band)
assert cold["samples"][0]["native_port_counts"]==[4,4]
mapping = hybrid_heat.assemble(report=cold,heat_fraction=.5,target=settings["target"],
                               keep_weights=True,include_leads=True,**drive)
rules = {k:settings[k] for k in ("materials","lead_materials","lead_mechanics")}
def uniform(model):
    return hybrid_heat.return_band(cold=model,mapping=mapping,temperature_K=[330.]*13,**rules)
hot = uniform(cold)
row = hot["report"]["samples"][0]
assert row["status"]=="solved" and row["native_port_counts"]==[2,2]
L = np.array([250,80,500,120,250])
nu = .25
C = np.array([70,25,70,25,70])*1e9*(1-nu)/((1+nu)*(1-2*nu))
thermal = 30*np.array([2,5,2,5,2])*1e-5*(1+nu)/(1-nu)
stress = -(L @ thermal)/(L @ (1/C))
strain = thermal + stress/C
s = hot["shared_solid"]
np.testing.assert_allclose(np.diff(s["bench_planes_nm"]),L*(1+strain),rtol=1e-13)
np.testing.assert_allclose([v["left_N"][2] for v in s["cuts"]],stress*(350e-9)**2,rtol=1e-12)
for field,e in zip(s["projection"]["fields"],strain):
    np.testing.assert_allclose(field["total"],np.diag([0,0,e]),atol=1e-15)
    np.testing.assert_allclose(field["stress_Pa"][2],stress,rtol=1e-12)
print(stress,strain,row["min_cosines"])
read = dict(drive,reference_planes_nm=row["reference_planes_nm"])
power = port_receiver.heat(report=hot["report"],heat_fraction=.5,**read)
assert abs(power["receiver"]["lines"][0]["balance_W"])<1e-16
missing = uniform(dict(cold,min_overlap=.99))
assert missing["report"]["samples"][0]["status"]=="missing_matched_block"
lost = port_receiver.heat(report=missing["report"],heat_fraction=.5,**read)
assert lost["grids"] is None and lost["receiver"]["uncovered_incident_power"]==9e-6
mount["laws"][2] = dict(mount["laws"][2],samples=mount["laws"][2]["samples"][:1])
assert uniform(cold)["report"]["samples"][0]["status"]=="unavailable_material"

# Remove spacer elements entirely. Each block has one fixed axial face.
mount["laws"][2] = mount["laws"][0]
body = mount["solid"]
body["tetrahedra"] = [body["tetrahedra"][i] for g in mount["groups"][::2] for i in g]
body["material_ids"] = [0]*18
body["fixed"].extend(range(26,36,3))
mount["groups"] = [list(range(6)),None,list(range(6,12)),None,list(range(12,18))]
free = uniform(cold)
assert free["shared_solid"]["cuts"]==[]
np.testing.assert_allclose(free["shared_solid"]["bench_planes_nm"],
                           [-250,.25,80,580.5,699.75,950],atol=1e-12,rtol=0)
assert free["report"]["samples"][0]["status"]=="solved"
