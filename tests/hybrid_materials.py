"""Thermal dispersion, direct hot solve, unmeasured wavelength and exterior loss."""
from os_photonics import hybrid_band, hybrid_heat, hybrid_facet
from os_photonics.utilities import guide
import numpy as np

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
def table(d):
    return dict(source="synthetic",samples=[[1540,3.4+d,.01],[1550,3.5+d,.02]])
spec = dict(model="temperature",temperature_K=300,thermal_index=dict(kind="synthetic",source="synthetic",
            planes=[dict(temperature_K=t,material=table(d)) for t,d in [(300,0),(320,.02)]]))
p["layers"] = [dict(guide=dict(p["left"],n_core=spec),length_nm=250,shape=[2,1,1])]
args = dict(source="synthetic",frequencies_Hz=["194e12","193e12"],parameters=p,min_overlap=.95)
r = hybrid_band.solve(**args)
assert r["status"]=="partial" and r["samples"][1]["status"]=="unavailable_material"
request = dict(report=r,heat_fraction=.5,source="synthetic",channels=["left0","right0"],
            phase="exp(-iwt)",reference_planes_nm=[0,250],power_unit="W",
            lines=[dict(frequency_Hz="194e12",incident=[[1,0],[0,0]])])
target = dict(frame="bench",origin_m=[-250e-9,-110e-9,0],shape=[2,1,1],spacing_m=[250e-9,220e-9,250e-9])
m = hybrid_heat.assemble(**request,target=target,keep_weights=True)
hot = hybrid_heat.return_band(cold=r,mapping=m,temperature_K=[305,315],materials=[dict(reference_K=300)])
q = hot["report"]["samples"][0]
assert q["materials"][0]["sample"]["thermal_sample"]["upper_weight"]==.5
w = q["wavelength_nm"]
u = (w-1540)/10
direct = hybrid_facet.solve(**dict(p,wavelength_nm=w,layers=[
    dict(guide=dict(p["left"],n_core=3.41+.1*u),length_nm=250,k_core=.01+.01*u)]))
assert np.allclose(q["S"],direct["fine"]["S"],atol=1e-11,rtol=0)
assert r["samples"][0]["S"]!=q["S"]
args["parameters"] = dict(p,left=dict(p["left"],n_core=table(0)))
assert hybrid_band.solve(**args)["samples"][0]["status"]=="unavailable_material"
print(q["materials"])
