"""Moving cladding interfaces on a shared synthetic solid."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=8,shape=[2,2,2],core_mask=[[True,False],[True,True]],length_nm=200)
band["parameters"]["layers"].append(dict(layer,length_nm=300))
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
mech["solid"]["materials"][0]["alpha_per_K"] = .001
mech["solid"]["fixed"] = list(range(12))
mech.update(relief_snap_nm=.001,groups=[list(range(6))]*2,relief_sweep=True,strain_kind="total")
mech["laws"] = [dict(mech["laws"][0],clad=dict(source=f"host {i}",
    samples=[[w,(p*np.eye(6)).tolist()] for w in [1540,1560]])) for i,p in enumerate([.25,-.1])]
settings["materials"] *= 2
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
case["physics_source"] = "os-physics 51155b9"
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
report = out["returned"]["report"]
profile = report["relief"]
fields = report["solid_projection"]["fields"]
rows = [x for x in report["samples"][0]["materials"] if x["field"]=="clad_photoelastic"]
assert {row["sample"]["source"] for row in rows}=={"host 0","host 1"}
assert len(rows)==sum(o[1]>=0 for o in profile["clad_sections"])
for row in rows:
    i,j = row["layer"],row["column"]
    owner = profile["clad_sections"][i][j]
    assert j==1 and owner>=0 and row["sample"]["source"]==f"host {owner}"
    strain = np.array(fields[owner]["clad_strain"][0])
    p = [.25,-.1][owner]
    n = layer["guide"]["n_clad"]
    expected = np.linalg.inv(np.eye(3)/n**2+p*(2*strain-np.diag(strain.diagonal())))
    np.testing.assert_allclose(expected,row["sample"]["epsilon_lossless"],atol=1e-14)
np.testing.assert_allclose([x["clad_volume_m3"][0] for x in fields],
                           np.array([200,300])*125**2*1e-27,atol=0,rtol=1e-12)
assert abs(out["history"][-1]["heat_W"]-out["history"][-1]["environment_W"])<1e-14
print(profile["planes_nm"],profile["clad_sections"],out["returned"]["mean_K"])
