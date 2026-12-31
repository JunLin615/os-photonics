"""Check per-line propagation, including glass phase and external admittances."""
from math import sqrt
import numpy as np
from os_photonics import wedge, wedge_system
from os_photonics.utilities import guide

job = guide("wedge_system")["example"]
plate = job["plate"]
glass = dict(model="sellmeier", source="synthetic", valid_nm=[500,700], terms=[[1.2,10000]])
plate.update(incident_n=dict(source="synthetic", samples=[[500,1.05,0],[700,1.01,0]]),
             substrate_n=glass, exit_n=dict(source="synthetic", samples=[[500,1.4,0],[700,1.3,0]]),
             layers=[dict(n=[1.85,.01],thickness_nm=75)])
system = wedge_system.solve(**job)
direct = wedge.solve(**plate,coherence=[0,.3,1])
assert direct["media_by_beam"] == system["media_by_beam"]
for j,b in enumerate(plate["beams"]):
    w = b["wavelength_nm"]
    n = dict(incident_n=1.05-.0002*(w-500), substrate_n=sqrt(1+1.2*w*w/(w*w-10000)),
             exit_n=1.4-.0005*(w-500))
    assert all(abs(system["media_by_beam"][j][k]-v)<1e-15 for k,v in n.items())
    single = wedge.solve(**dict(plate,beams=[b],**n),coherence=[0,.3,1])
    for r,s in zip(single["cases"],direct["cases"]):
        for key in ("slit_R_W","slit_T_W"):
            assert abs(r[key]-s["by_beam"][j][key])<1e-15
for c in job["channels"]:
    coeff = system["channels"][c["id"]]["coefficients_W"]
    for s in direct["cases"]:
        power = sum(a*b["slit_"+c["port"]+"_W"] for a,b in zip(c["weights"],s["by_beam"]))
        assert abs(np.polynomial.polynomial.polyval(s["coherence"],coeff)-power)<1e-16
print(system["media_by_beam"], [s["slit_T_W"] for s in direct["cases"]])
for bad in (dict(substrate_n=dict(glass,valid_nm=[500,600])),dict(exit_n=[1,.002]),
            dict(incident_n=dict(source="test",samples=[[500,1,0],[700,1,.001]]))):
    try:
        wedge_system.solve(**dict(job,plate=dict(plate,**bad)))
    except ValueError:
        continue
    raise AssertionError(bad)
