"""Transverse temperatures follow their original columns across a moving joint."""
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(save_traces=True,frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=8,shape=[2,2,1],core_mask=[[True,False],[True,True]],length_nm=200)
band["parameters"]["layers"].append(dict(layer,length_nm=300))
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
mech["solid"]["materials"][0]["alpha_per_K"] = .001
mech["solid"]["fixed"] = list(range(12))
mech.update(relief_snap_nm=.5,groups=[list(range(6))]*2,relief_sweep=True,strain_kind="total")
mech["laws"] = [dict(mech["laws"][0],clad=dict(source=f"host {i}",
    samples=[[w,(p*np.eye(6)).tolist()] for w in [1540,1560]])) for i,p in enumerate([.25,-.1])]
settings.update(transverse=True)
settings["materials"] = [dict(settings["materials"][0],clad=dict(settings["materials"][0],dn_dK=p,dk_dK=0.))
                         for p in [-.001,.002]]
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
case["physics_source"] = "os-physics 51155b9"
for alternate in (False,True):
    if alternate:
        band["parameters"]["layers"][1]["core_mask"] = [[False,True],[True,True]]
    out = hybrid_loop.solve(**case)
    assert out["status"]=="converged",out["status"]
    report = out["returned"]["report"]
    profile = report["relief"]
    assert report["samples"][0]["aligned_H"]
    temps = out["returned"]["column_K"]
    print(temps,profile["planes_nm"])
    assert abs(temps[0][0]-temps[0][1])>1
    assert np.allclose(out["returned"]["clad_mean_K"],[temps[0][1],temps[1][0 if alternate else 1]])
    layers = report["tables"][0]["parameters"]["layers"]
    for slab,cores,hosts in zip(layers,profile["column_sections"],profile["clad_sections"]):
        for j,(core,host) in enumerate(zip(cores,hosts)):
            region = "core" if core>=0 else "clad"
            owner = max(core,host)
            n = layer["guide"]["n_"+region]
            if owner>=0:
                law = settings["materials"][owner]
                if host>=0:
                    law = law["clad"]
                n += law["dn_dK"]*(temps[owner][j]-law["reference_K"])
            assert abs(slab["column_index"][j][0]-n)<1e-12
    assert abs(out["history"][-1]["heat_W"]-out["history"][-1]["environment_W"])<1e-14
    if alternate:
        # Check material identity from original masks and independent z cuts.
        cuts = np.array([profile["entrance_nm"], *profile["joints_nm"], profile["exit_nm"]]).reshape(3,4)
        masks = np.array([[True,False,True,True],[False,True,True,True]])
        for i,(a,b) in enumerate(zip(profile["planes_nm"],profile["planes_nm"][1:])):
            mid = (a+b)/2
            for j in range(4):
                owner = np.flatnonzero((cuts[:-1,j]<mid)&(cuts[1:,j]>mid))
                core,host = -1,-1
                if len(owner):
                    k = int(owner[0])
                    if masks[k,j]:
                        core = k
                    else:
                        host = k
                assert profile["column_sections"][i][j]==core
                assert profile["clad_sections"][i][j]==host
        evidence = report["samples"][0]["materials"]
        observed = {(r["column"],r["sample"]["source"]) for r in evidence if r["field"]=="clad_photoelastic"}
        assert observed == {(1,"host 0"),(0,"host 1")}
