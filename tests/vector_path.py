"""Independent discrete PEC dispersion, absolute normalization and receiver replay."""
from cmath import exp
import json
from math import pi, sin, sqrt
from pathlib import Path

from os_photonics.port_receiver import solve as receive
from os_photonics.touchstone import solve as cascade
from os_photonics.utilities import guide
from os_photonics.vector_path import solve

case = guide("vector_path")["example"]
out = solve(**case)
assert out["status"] == "partial"
assert out["samples"][-1]["through"] is None and out["samples"][-1]["status"] == "incomplete_basis"


def through(w, cells):
    beta = sqrt((2*pi*1.5/w)**2-(2*sin(pi/(2*cells))/250)**2)
    return exp(1j*beta*10000)


for row in out["samples"][:2]:
    assert abs(complex(*row["through"])-through(row["wavelength_nm"], 4)) < 1e-8
    assert abs(row["mode"]["power_W"]-1) < 1e-10
uncertain = solve(**dict(case, n_eff_error=.1))
assert uncertain["status"] == "unavailable"
assert uncertain["samples"][0]["status"] == "unresolved_assignment"

root = Path(__file__).resolve().parents[1]/"examples"/"touchstone"
request = json.loads((root/"modes.json").read_text())
for c in request["components"]:
    c.update(power_unit="W", text=(root/"converter.s4p").read_bytes())
for i, link in enumerate(request["links"]):
    del link["slab"]
    link.update(source="synthetic PEC", vector=dict(case, order=i, reference_wavelength_nm=1550))
    del link["vector"]["wavelengths_nm"]
report = cascade(**request)
assert report["status"] == "partial" and report["solved"] == 2
for row in report["samples"]:
    w = row["wavelength_nm"]
    assert abs(complex(*row["outgoing"][3])-.48*(through(w, 4)+through(w, 3))) < 1e-8
    assert abs(row["balance_error_W"]) < 1e-12
r = receive(report=report, source="synthetic discrete line powers",
            phase="exp(-iwt)", power_unit="W", channels=["L0","L1","R0","R1"],
            reference_planes_nm=[0,0,14000,14000],
            lines=[dict(frequency_Hz=f, incident=[[1,0],[0,0],[0,0],[0,0]])
                   for f in request["frequencies_Hz"]])
assert r["uncovered_incident_power"] == 1 and abs(sum(r["covered_output_power"])-2) < 1e-12
