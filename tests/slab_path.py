"""Dispersive propagation and feedback with explicit missing modes."""
import json
from math import exp, isclose
from pathlib import Path
from os_photonics.slab_path import solve
from os_photonics.touchstone import solve as circuit
from os_photonics.utilities import guide

case = guide("slab_path")["example"]
r = solve(**case)
a, b = r["samples"]
assert r["status"] == "partial" and a["status"] == "guided"
assert b["status"] == "cutoff" and b["through"] is None
assert isclose(abs(complex(*a["through"]))**2, exp(-.001))
assert isclose(a["group_delay_fs"], a["n_group"]*10000/299.792458)
table = dict(source="synthetic", samples=[[1000, 2], [1500, 2]])
a, b = solve(**dict(case, n_core=table, order=0, polarization="TM"))["samples"]
assert a["through"] and a["group_delay_fs"] is None
assert b["status"] == "outside_material_domain" and b["through"] is None

root = Path(__file__).resolve().parents[1]/"examples"/"touchstone"
request = json.loads((root/"slab.json").read_text())
for c, name in zip(request["components"], ["input", "filter"]):
    c["text"] = (root/(name+".s2p")).read_bytes()
report = circuit(**request)
assert report["solved"] == 2 and len(report["uncovered"]) == 1
for sample, row, reflection in zip(report["samples"], report["paths"][0]["samples"], [-.3, .3]):
    assert sample["wavelength_nm"] == row["wavelength_nm"]
    z = complex(*row["through"])
    assert abs(complex(*sample["S"][1][0])-.48j*z/(1-.2*reflection*z*z)) < 1e-14
    assert sample["link_losses_W_m"][0] > 0
request["links"][0]["slab"]["order"] = 1
out = circuit(**request)
assert out["solved"] == 0 and all(r["status"] == "unavailable_mode" and r["S"] is None
                                  for r in out["samples"])
