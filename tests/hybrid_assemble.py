"""Two displaced sections, analytic volume fractions, clipping and spectral gaps."""
import math
from os_photonics import hybrid_band, hybrid_bend, hybrid_heat
from os_photonics.utilities import guide

bend = guide("hybrid_bend")["example"]
bend.pop("wavelength_nm")
params = hybrid_bend.sections(**bend,material=dict(shape=[2,2,2],k_core=.01))
report = hybrid_band.solve(source="synthetic",parameters=params,frequencies_Hz=["194e12"],min_overlap=.9)
target = dict(frame="bench",origin_m=[-200e-9,-125e-9,0],shape=[2,1,2],spacing_m=[200e-9,250e-9,450e-9])
line = dict(frequency_Hz="194e12",incident=[[.001,0],[0,0],[0,0],[0,0]])
request = dict(report=report,heat_fraction=.5,source="synthetic",channels=["left0","left1","right0","right1"],
               phase="exp(-iwt)",reference_planes_nm=[0,0,900,900],power_unit="W")
r = hybrid_heat.assemble(**request,lines=[line],target=target)
assert r["status"]=="mapped"
# Smoothstep at 1/4 gives a centre at -27.5 nm. The next slice mirrors it.
for width,value in zip([152.5,97.5,97.5,152.5],r["core_fraction"]):
    assert abs(width/200-value) < 1e-12
assert abs(sum(r["covered_heat_W"])-.5*sum(s["flux_loss_W"] for s in r["sections"])) < 1e-15
clipped = hybrid_heat.assemble(**request,lines=[line],target=dict(target,shape=[1,1,2]))
assert clipped["grid"] is None and clipped["uncovered_sections"] == [0,1]
assert math.isclose(sum(clipped["covered_heat_W"]),sum(r["covered_heat_W"][::2]))
partial = hybrid_heat.assemble(**request,lines=[line,dict(line,frequency_Hz="190e12")],target=target)
assert partial["grid"] is None and partial["uncovered_incident_W"] == 1e-6
print(r["core_fraction"],sum(r["covered_heat_W"]))
weighted = hybrid_heat.assemble(**request,lines=[line],target=target,keep_weights=True)
law = dict(reference_K=300,valid_K=[290,320],dn_dK=.001,dk_dK=.0001)
hot = hybrid_heat.return_band(cold=report,mapping=weighted,temperature_K=[300,310,310,300],materials=[law]*2)
for t in hot["mean_K"]:
    assert abs(t-303.9)<1e-10
assert hot["report"]["samples"][0]["S"] != report["samples"][0]["S"]
assert report["tables"][0]["parameters"]["layers"][0]["k_core"] == .01
try:
    hybrid_heat.return_band(cold=report,mapping=weighted,temperature_K=[300,325,310,300],materials=[law]*2)
except ValueError as exc:
    assert "domain" in str(exc)
else:
    raise AssertionError("individual cell outside thermal range")
