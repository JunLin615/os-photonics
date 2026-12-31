"""Saved two-frequency report with incoherent lines and coherent counter-launch."""
import json
import math
from os_photonics import hybrid_heat, hybrid_band
from os_photonics.utilities import guide

p = guide("hybrid_band")["example"]
p["parameters"]["layers"] = [dict(guide=p["parameters"]["left"],length_nm=350,shape=[2,2,2],
                                 k_core=.01,k_clad=.003,padding=[1,1])]
r = json.loads(json.dumps(hybrid_band.solve(**p)))
lines = [dict(frequency_Hz=f,incident=[[.001,0],[0,0],[0,.0005],[0,0]]) for f in p["frequencies_Hz"]]
params = dict(report=r,index=0,heat_fraction=.8,source="synthetic drive",
              channels=["left0","left1","right0","right1"],reference_planes_nm=[0,0,350,350],
              phase="exp(-iwt)",power_unit="W")
result = hybrid_heat.band(**params,lines=lines)
assert result["status"] == "computed"
assert math.isclose(result["receiver"]["incident_power"],2.5e-6)
total = result["covered"]
assert abs(sum(total["heat_W"])/.8+total["outside_W"]-total["flux_loss_W"]) < 1e-14
for line in result["receiver"]["lines"]:
    assert abs(line["power"]["balance_W"]) < 1e-15
missing = dict(lines[0],frequency_Hz="192e12")
partial = hybrid_heat.band(**params,lines=lines+[missing])
assert partial["covered"] == total and partial["grid"] is None
assert math.isclose(partial["receiver"]["uncovered_incident_power"],1.25e-6)
assert hybrid_heat.band(**params,lines=[missing])["covered"] is None
print(total["flux_loss_W"],total["outside_W"],sum(total["heat_W"]))
