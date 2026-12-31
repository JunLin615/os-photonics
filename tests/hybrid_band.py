"""Synthetic degenerate transport, unavailable lines and exact export."""
import numpy as np
from os_photonics import hybrid_band, port_receiver, touchstone
from os_photonics.utilities import guide

anchor = np.eye(3)
turn = np.array([[.6,.8,0],[-.8,.6,0],[0,0,-1]])
rotation, scores = hybrid_band._align(anchor, turn, [2,1])
assert np.allclose(turn.T @ rotation, anchor) and np.allclose(scores, 1)
p = guide("hybrid_band")["example"]
r = hybrid_band.solve(**p)
assert r["solved"] == 2
component = touchstone.export_snp(r)
read = touchstone.read_snp(**component)
for row in r["samples"]:
    assert next(s for s in read["samples"] if s["frequency_Hz"] == row["frequency_Hz"])["S"] == row["S"]
    assert abs(complex(*row["S"][2][0])-1) < 1e-10
for report in (r, hybrid_band.solve(**dict(p,min_overlap=.999999))):
    out = port_receiver.solve(report=report, source="synthetic",
          channels=component["channels"], reference_planes_nm=[0]*4, phase="exp(-iwt)", power_unit="W",
          lines=[dict(frequency_Hz=f,incident=[[1,0],[0,1],[0,0],[0,0]]) for f in p["frequencies_Hz"]])
    assert out["uncovered_incident_power"] == 2*(2-report["solved"])
    assert abs(sum(out["covered_output_power"])-2*report["solved"]) < 1e-10
assert report["samples"][1]["status"] == "weak_overlap"
