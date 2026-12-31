"""Mixed strained materials in the same swept slab."""
from copy import deepcopy
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=8)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
mech.update(relief_snap_nm=.001)
mech["solid"]["materials"][0]["alpha_per_K"] = .001
settings.update(save_previous_grid=True)
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,1,4],spacing_m=[125e-9,250e-9,130e-9])
case["physics_source"] = "os-physics 51155b9"
layer.update(length_nm=200)
other = dict(layer,length_nm=300,guide=dict(layer["guide"],n_core=3.42),k_core=.015)
band["parameters"]["layers"].append(other)
settings["materials"].append(dict(settings["materials"][0],dn_dK=.002))
solid = mech["solid"]
law = deepcopy(mech["laws"][0])
law["source"] = "synthetic second"
for _,coeff in law["samples"]:
    coeff[0][0] = -.2
mech["laws"].append(law)
mech.update(groups=[list(range(6))]*2,relief_sweep=True,strain_kind="total")
solid["fixed"] = list(range(12))
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
check = audit(out,settings)
print(check)
assert abs(check["generation_minus_bath_W"])<1e-14
assert abs(check["transfer_difference_W"])<1e-15
state = out["returned"]
report = state["report"]
sample = report["samples"][0]
owners = report["relief"]["column_sections"]
assert [1,0] in owners
print(owners,state["mean_K"])
# The same reference column is used on either side of an axial split.
seen = {}
for row in sample["materials"]:
    if row["field"]!="photoelastic":
        continue
    i,j = row["layer"],row["column"]
    owner = owners[i][j]
    assert owner>=0
    evidence = row["sample"]
    assert evidence["source"]==mech["laws"][owner]["source"]
    strain = np.asarray(report["solid_projection"]["fields"][owner]["column_strain"][j])
    np.testing.assert_allclose(strain,evidence["strain"],atol=1e-15)
    n = report["tables"][0]["parameters"]["layers"][i]["column_index"][j][0]
    p = .1+.005*(sample["wavelength_nm"]-1540)
    expected = 1/(1/n**2+strain.diagonal()*[p if owner==0 else -.2,p,p])
    np.testing.assert_allclose(evidence["epsilon_lossless"],np.diag(expected),rtol=1e-13)
    if (owner,j) in seen:
        assert seen[owner,j]==evidence
    seen[owner,j] = evidence
assert len(seen)==4
print([row["epsilon_lossless"][0][0] for row in seen.values()])
