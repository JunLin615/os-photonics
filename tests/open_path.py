"""Synthetic open guide, independent phase and port checks."""
import json
import math
import subprocess
import sys
from os_photonics import open_path, path_ports, touchstone
from os_photonics.utilities import guide

p = guide("open_path")["example"]
r = open_path.solve(**p)
assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.open_path"],
                                         input=json.dumps(p),text=True)) == r
a,b,d = r["samples"]
assert b["overlap"] > .999 and 2.23 < b["n_eff"] < 2.24
# ng = n - lambda dn/dlambda
assert abs(b["group_index"]-(b["n_eff"]-1550*(d["n_eff"]-a["n_eff"])/4)) < .0001
fine = open_path.solve(**dict(p,wavelengths_nm=[1549,1550,1551]))["samples"][1]
assert abs(fine["beta2_fs2_mm"]/b["beta2_fs2_mm"]-1) < .001
gap = open_path.solve(**dict(p,n_core=[3.48,1.44,3.48]))
assert gap["status"] == "partial" and gap["samples"][1]["through"] is None
assert gap["samples"][2]["segment"] == 2
assert open_path.solve(**dict(p,min_overlap=1))["samples"][1]["status"] == "ambiguous"
params = dict(p,alpha_power_m_inv=100)
del params["wavelengths_nm"]
ports = path_ports.solve(model="open",source="synthetic",parameters=params,channels=["L","R"],
                         frequencies_Hz=["193e12","194e12"],reference_ohm=50)
assert ports["solved"] == 2
for t in touchstone.read_s2p(**touchstone.export_s2p(ports))["samples"]:
    assert abs(abs(complex(*t["S"][0][1]))**2-math.exp(-.001)) < 1e-12
