"""Check thermally displaced reference planes, phase and section widths."""
from os_photonics import hybrid_band, hybrid_heat
from os_photonics.utilities import guide
import cmath
import math

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=p["left"],length_nm=500,shape=[1,1,1])]
cold = hybrid_band.solve(parameters=p,frequencies_Hz=["194e12"],min_overlap=.9,source="synthetic")
target = dict(frame="bench",origin_m=[-250e-9,-110e-9,0],shape=[1,1,1],spacing_m=[500e-9,220e-9,500e-9])
mapping = hybrid_heat.assemble(report=cold,target=target,keep_weights=True,heat_fraction=.5,source="synthetic",
               channels=["left0","right0"],reference_planes_nm=[0,500],phase="exp(-iwt)",power_unit="W",
               lines=[dict(frequency_Hz="194e12",incident=[[1,0],[0,0]])])
request = dict(cold=cold,mapping=mapping,temperature_K=[310],
               materials=[dict(reference_K=300,valid_K=[290,320],dn_dK=0,dk_dK=0)])
report = hybrid_heat.return_band(**request,expansion_per_K=[[0,0,.001]])["report"]
row = report["samples"][0]
assert row["reference_planes_nm"] == [0,505]
phase = math.tau*505*row["ports"][0]["n_eff"]/row["wavelength_nm"]
assert abs(complex(*row["S"][1][0])-cmath.exp(1j*phase))<1e-10
hot = hybrid_heat.return_band(**request,expansion_per_K=[[.001,.002,0]])["report"]
params = hot["tables"][0]["parameters"]
assert params["layers"][0]["guide"]["core_nm"]==[505,224.4]
assert params["left"]["core_nm"]==p["left"]["core_nm"]==[500,220]
