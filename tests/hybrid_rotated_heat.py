"""Diamond clipping and coherent rotated-cell dissipation."""
import math
from os_photonics import hybrid_heat, hybrid_band
from os_photonics.utilities import guide

p = guide("hybrid_band")["example"]
p["frequencies_Hz"] = ["194e12"]
p["parameters"]["layers"] = [dict(guide=dict(p["parameters"]["left"],angle_rad=math.pi/4),
                                   k_core=.01,length_nm=300,nodes=10,shape=[2,2,2])]
report = hybrid_band.solve(**p)
request = dict(report=report,heat_fraction=.5,source="synthetic",channels=["left0","left1","right0","right1"],
               phase="exp(-iwt)",reference_planes_nm=[0,0,300,300],power_unit="W",
               lines=[dict(frequency_Hz="194e12",incident=[[1,0],[0,0],[0,1],[0,0]])])
target = dict(frame="bench",origin_m=[-200e-9,-200e-9,0],shape=[4,4,1],spacing_m=[100e-9,100e-9,300e-9])
result = hybrid_heat.assemble(**request,target=target)
assert result["status"]=="mapped"
assert abs(sum(result["covered_heat_W"])-.5*result["sections"][0]["flux_loss_W"])<1e-10
fraction = result["core_fraction"]
assert abs(sum(fraction)-6.25)<1e-12 and fraction[0]==0
assert abs(fraction[5]-(1-.5*(2-1.25*math.sqrt(2))**2))<1e-12
crop = hybrid_heat.assemble(**request,target=dict(target,shape=[2,4,1]))
assert crop["grid"] is None and abs(sum(crop["core_fraction"])-3.125)<1e-12
print(result["sections"])
