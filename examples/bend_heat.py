"""Synthetic broadband S-bend with prescribed uniform heat conductivity."""
import math
from os_photonics import hybrid_band, hybrid_bend, hybrid_heat
from os_photonics.utilities import guide
from os_physics import solve

bend = guide("hybrid_bend")["example"]
bend.pop("wavelength_nm")
parameters = hybrid_bend.sections(**bend,material=dict(shape=[2,2,3],k_core=.01))
frequencies = ["194e12","193e12"]
report = hybrid_band.solve(source="synthetic",parameters=parameters,frequencies_Hz=frequencies,min_overlap=.9)
lines = [dict(frequency_Hz=f,incident=[[.001,0],[0,0],[0,0],[0,0]]) for f in frequencies]
target = dict(frame="bench",origin_m=[-200e-9,-200e-9,0],shape=[4,4,6],spacing_m=[100e-9,100e-9,150e-9])
r = hybrid_heat.assemble(report=report,keep_weights=True,heat_fraction=.5,target=target,lines=lines,source="synthetic",
                         channels=["left0","left1","right0","right1"],phase="exp(-iwt)",
                         reference_planes_nm=[0,0,900,900],power_unit="W")
assert r["status"]=="mapped"
thermal = dict(r["grid"],k_W_mK=1,faces={"z-":dict(temperature_K=300)})
result = solve(dict(kind="thermal",grid=thermal))
power = math.fsum(r["covered_heat_W"])
assert abs(sum(result["environment_W"])-power)<1e-15
moment = math.fsum((i//16+.5)*150e-9*w for i,w in enumerate(r["covered_heat_W"]))
rise = math.fsum(result["temperature_K"][-16:])/16-300
assert abs(rise-moment/(400e-9)**2)<1e-9
print(power,rise,max(result["temperature_K"]))
law = dict(reference_K=300,valid_K=[290,320],dn_dK=.001,dk_dK=.0001)
hot = hybrid_heat.return_band(cold=report,mapping=r,temperature_K=result["temperature_K"],
                              materials=[law]*len(parameters["layers"]))
assert hot["status"]=="solved" and 300 < hot["mean_K"][0] < hot["mean_K"][1]
assert hot["report"]["samples"][0]["S"] != report["samples"][0]["S"]
print(hot["mean_K"])
