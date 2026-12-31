"""Synthetic identity, mirror exchange, continuum, independent core trial."""
import math
import json
import subprocess
import sys
from os_photonics import open_facet
from os_photonics.utilities import guide

p = guide("open_facet")["example"]
r = open_facet.solve(**p)
assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.open_facet"],
                                         input=json.dumps(p),text=True)) == r
assert r["status"] == "computed"
for key in ("base","fine","wide"):
    q = r[key]
    assert q["reciprocity_error"] < 1e-12
    assert all(abs(d["balance_W"]) < 1e-12 for d in q["drives"])
    assert .005 < q["drives"][0]["right"]["radiation_W"] < .02
# Rayleigh quotient of a single separable Gaussian is a lower bound here.
sx,sy = p["scale_nm"]
fraction = math.erf(3500/sx)*math.erf(2750/sy)
bound = 1.45**2 + (1.46**2-1.45**2)*fraction - .5*(sx**-2+sy**-2)*(1550/math.tau)**2
assert bound < r["fine"]["ports"][0]["n_eff"]**2 < 1.46**2
same = open_facet.solve(**dict(p,right=p["left"]))["fine"]
assert abs(complex(*same["S"][0][1])-1) < 1e-12
reverse = open_facet.solve(**dict(p,left=p["right"],right=p["left"]))["fine"]
assert abs(complex(*reverse["S"][1][1])-complex(*r["fine"]["S"][0][0])) < 1e-12
free = dict(p["right"],n_core=1.45)
exit_face = open_facet.solve(**dict(p,right=free))["fine"]
assert len(exit_face["ports"]) == 1 and exit_face["drives"][0]["right"]["radiation_W"] > .99
assert open_facet.solve(**dict(p,left=free,right=free))["status"] == "no_guided_trial"
# Keep installed discovery and study recording usable without optional NumPy.
from unittest.mock import patch
with patch.object(open_facet, "np", None):
    assert open_facet.solve(**p) == dict(status="missing_dependency", package="numpy")
