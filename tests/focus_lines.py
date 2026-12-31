"""Two independent pumps affect one probe through a shared thermal path."""
import json
import numpy as np
from os_photonics.focus_loss import steady,solve
from os_photonics.utilities import guide

a = guide("focus_loss")["example"]
a["glass_pupil"].update(na=.8,radial=20,azimuth=12)
a.update(receivers=[dict(side="front",na=.8,jones=a["jones"])])
b = dict(a,wavelength_nm=620,glass_pupil=dict(a["glass_pupil"],power_W=.002),
         support_layers=[dict(layer,n=[1.7,.03]) for layer in a["support_layers"]])
net = dict(source="synthetic",nodes=[dict(bath_W_K=.0001),{}],links=[[0,1,.00005]],
           bath_K=300,tolerance_K=1e-9)
cold = steady(case=[a,b],**net)
assert cold["status"]=="computed"
q = np.add(*[solve(**c)["absorbed_W"] for c in (a,b)])
rise = sum(q)/.0001
assert np.allclose(cold["history"][-1]["temperature_K"],[300+rise,300+rise+q[1]/.00005],
                   rtol=0,atol=1e-12)
net["nodes"][0]["expansion_K_inv"]=.001
out = steady(case=[a,b],line_laws=[[dict(dn_dK=.002),{}],[{},dict(heat_fraction=.25)]],**net)
json.dumps(out,allow_nan=False)
assert out["status"]=="computed"
last = out["history"][-1]
assert last["line_heat_W"][1][1]==.25*out["optical"][1]["absorbed_W"][1]
assert len({c["support_layers"][0]["thickness_nm"] for c in out["case"]})==1
single = steady(case=a,**net,line_laws=[[dict(dn_dK=.002),{}]])
read = lambda r:r["receivers"][0]["total_W"]
print(last["temperature_K"],read(single["optical"]),read(out["optical"][0]))
assert abs(read(single["optical"])-read(out["optical"][0]))>1e-10
assert steady(case=[a,dict(b,tolerance=1e-24)],**net)["status"]=="quadrature_unresolved"
try:
    steady(case=[a,dict(b,support_layers=b["support_layers"][1:])],**net)
except ValueError as exc:
    assert "geometry" in str(exc)
else:
    raise AssertionError("inconsistent shared geometry")
