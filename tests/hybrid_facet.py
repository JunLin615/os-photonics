"""Synthetic hybrid junction and independent magnetic variational control."""
import json
import subprocess
import sys
from os_photonics import hybrid_facet, solve
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
r = hybrid_facet.solve(**p)
assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.hybrid_facet"],
                                         input=json.dumps(p),text=True)) == r
assert r["status"] == "computed"
for key in ("base","fine","wide"):
    q = r[key]
    assert q["reciprocity_error"] < 1e-10
    assert all(abs(d["balance_W"]) < 1e-10 for d in q["drives"])
    assert all(d["decaying"] and d["continuum"] for d in q["diagnostics"])
ref = solve(dict(task="rectbound",wavelength_nm=1550,polarization="Ex",**p["left"]))["result"]
neff = r["fine"]["ports"][0]["n_eff"]
assert ref["fine"]["witness_n_eff"] < neff < ref["slab_upper_n_eff"]
print(neff,ref["fine"]["n_eff"],r["fine"]["drives"][0])
def swap(side):
    return dict(side,core_nm=side["core_nm"][::-1])
turned = hybrid_facet.solve(**dict(p,polarization="Ey",left=swap(p["left"]),
                                  right=swap(p["right"]),scale_nm=p["scale_nm"][::-1]))
for side in ("left","right"):
    for k,v in r["fine"]["drives"][0][side].items():
        assert abs(turned["fine"]["drives"][0][side][k]-v) < 1e-10
identity = hybrid_facet.solve(**dict(p,right=p["left"]))
assert abs(complex(*identity["fine"]["S"][0][1])-1) < 1e-10
free = hybrid_facet.solve(**dict(p,right=dict(p["right"],n_core=1.44)))
assert len(free["fine"]["ports"]) == 1
assert .7 < free["fine"]["drives"][0]["right"]["radiation_W"] < .95
