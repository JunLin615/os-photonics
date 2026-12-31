"""Synthetic fifth-channel heating, constrained return and circular limit."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_band, hybrid_heat, hybrid_fiber, hybrid_solid

cmd = [sys.executable,"-BI","-m","os_photonics."]
request = subprocess.check_output([*cmd[:-1],cmd[-1]+"hybrid_fiber","--thermal-example"])
case = json.loads(request)
assert case==hybrid_fiber.thermal_example()
out = json.loads(subprocess.check_output([*cmd[:-1],cmd[-1]+"hybrid_loop"],input=request))
assert out["status"]=="converged",out["status"]
settings = case["settings"]
mapping = out["mapping"]
hot = out["returned"]["report"]
assert hot["tables"][0]["subspaces"]==case["band"]["subspaces"]
assert hot["mechanics"]["planes_nm"][-1]>1400
assert all(s["flattening_max_m"]>0 for s in hot["mechanics"]["sections"])
assert {r["field"] for r in hot["samples"][0]["materials"]}>={"photoelastic","clad_photoelastic"}
mix = mapping["thermal_mix"]
fractions = np.array(mix["section_fractions"])
assert (fractions.sum(axis=-1)>0).all()
np.testing.assert_allclose(fractions.sum(axis=(0,1))+mix["background_fraction"],1)
np.testing.assert_allclose(fractions[:,0].sum(axis=0),mapping["core_fraction"],atol=1e-13)
# Independent optical power accounting using output amplitudes, exterior
# radiation and integrated Joule cells. No thermalization factor in this sum.
row = hot["samples"][0]
S = np.asarray(row["S"])
guided = 9e-6*np.sum(S[:,4,:]**2)
radiated = 9e-6*sum(r[4][4][0] for r in row["radiation"].values())
absorbed = sum(sum(sec["absorbed_W"]) for sec in out["output_power"]["covered_sections"])
np.testing.assert_allclose(guided+radiated+absorbed,9e-6,rtol=1e-10)
print("watts",guided,radiated,absorbed)
heat = sum(sum(s["region_heat_W"].values()) for s in mapping["sections"])
assert all(min(s["region_heat_W"].values())>0 for s in mapping["sections"])
np.testing.assert_allclose(sum(out["thermal"]["environment_W"]),heat,rtol=1e-9)
print("heat",heat,[s["region_heat_W"] for s in mapping["sections"]],hot["mechanics"]["planes_nm"])
print("residuals", [r["residual_K"] for r in out["history"]])
small = dict(settings["target"],shape=[2,4,4])
cut = hybrid_heat.assemble(report=hot,target=small,heat_fraction=settings["heat_fraction"],**out["output_drive"])
assert cut["status"]=="partial" and cut["uncovered_sections"]==[0,1] and cut["grid"] is None
assert all(0<s["unmapped_heat_W"]<s["heat_W"] for s in cut["sections"])
print("unmapped",sum(s["unmapped_heat_W"] for s in cut["sections"]))

fiber = hybrid_fiber.example()
fiber.update(stations=[[0,0,0,1100,1100,0],[500,0,0,1100,1100,0]],slices=[1])
errors = []
for n in (2,4):
    f = dict(fiber,frequencies_Hz=["194e12","130e12"] if n==2 else ["194e12"])
    band = hybrid_fiber.thermal_band(fiber=f,divisions=n,rings=n//2,depth_cells=1,k_core=0)
    layer = band["parameters"]["layers"][0]
    layer["column_index"] = hybrid_solid.finite_columns(layer,[1.,0.])
    report = hybrid_band.solve(**band)
    row = report["samples"][0]
    assert row["status"]=="solved",row["status"]
    raw = np.array(row["S"])
    S = raw[...,0]+1j*raw[...,1]
    neff = [p["n_eff"] for p in row["native_ports"][:6]]
    reference = np.exp(2j*np.pi*np.array(neff)*500*194e12/299792458e9)
    errors.append(float(np.linalg.norm(S[6:,:6]-np.diag(reference),2)))
    print("circular",n,errors[-1],abs(S[:6,:6]).max())
    if n==2:
        line = dict(frequency_Hz="194e12",incident=[[0,0]]*4+[[1,0]]+[[0,0]]*7)
        drive = dict(source="synthetic",channels=row["channels"],reference_planes_nm=row["reference_planes_nm"],
                     power_unit="W",phase="exp(-iwt)",lines=[line,dict(line,frequency_Hz="130e12")])
        target = dict(frame="bench",origin_m=[-1.2e-6,-1.2e-6,0],shape=[1,1,1],spacing_m=[2.4e-6,2.4e-6,5e-7])
        m = hybrid_heat.assemble(report=report,target=target,heat_fraction=1,**drive)
        print(report["samples"][1]["status"],m["uncovered_incident_W"])
        assert report["samples"][1]["status"]=="incompatible_subspaces"
        assert m["status"]=="partial" and m["grid"] is None and m["uncovered_incident_W"]==1
assert errors[1]<errors[0]
