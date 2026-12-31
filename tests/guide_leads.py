"""Finite absorbing feed sections, with lossless power waves at the bench planes."""
import numpy as np
from os_photonics import hybrid_facet, hybrid_band, hybrid_heat, port_receiver
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=p["left"],k_core=.01,length_nm=400,shape=[2,1,2],nodes=12)]
planes = [-270,1000]
args = dict(parameters=p,frequencies_Hz=["250e12"],min_overlap=.9,source="synthetic",
            exterior_planes_nm=planes)
incident = [[.01,0],[0,.005]]
request = dict(source="synthetic",channels=["left0","right0"],reference_planes_nm=planes,
               phase="exp(-iwt)",power_unit="W",lines=[dict(frequency_Hz="250e12",incident=incident)])
bare = hybrid_band.solve(**args)
for leads in (dict(left={}),dict(right={}),dict(left={},right={})):
    exact = hybrid_band.solve(**args,exterior_leads=leads)
    np.testing.assert_allclose(bare["samples"][0]["S"],exact["samples"][0]["S"],atol=1e-12)
    line = port_receiver.heat(report=exact,heat_fraction=.5,**request)["receiver"]["lines"][0]
    assert abs(line["balance_W"])<1e-15
    assert max(map(abs,line["lead_absorbed_W"].values()))<1e-15

# Uniform material and fixed planes. Expansion transfers a slice from the
# right lead to the device, preserving the exterior response and total loss.
leads = dict(left=dict(k_core=.01),right=dict(k_core=.01))
report = hybrid_band.solve(**args,exterior_leads=leads)
mapping = hybrid_heat.assemble(report=report,heat_fraction=.5,keep_weights=True,
    target=dict(frame="bench",origin_m=[-5e-7,-5e-7,0],shape=[1,1,1],spacing_m=[1e-6]*3),**request)
hot = hybrid_heat.return_band(cold=report,mapping=mapping,temperature_K=[350],
    materials=[dict(reference_K=300,valid_K=[300,400],dn_dK=0,dk_dK=0)],
    expansion_per_K=[[0,0,.001]])["report"]
full = hybrid_facet.solve(**dict(p,layers=[dict(p["layers"][0],length_nm=1270)]),
                          wavelength_nm=report["samples"][0]["wavelength_nm"])["fine"]
reference = hybrid_facet.drive(full,incident)
for model,length in ((report,400),(hot,420)):
    sample = model["samples"][0]
    assert sample["facet_planes_nm"]==[0,length]
    np.testing.assert_allclose(sample["S"],full["S"],atol=1e-12)
    data = port_receiver.heat(report=model,heat_fraction=.5,**request)
    section, = data["covered_sections"]
    assert section["grid"]["origin_m"][2]==0 and abs(section["quadrature_delta_W"])<1e-15
    line, = data["receiver"]["lines"]
    assert abs(line["balance_W"])<1e-15 and min(line["lead_absorbed_W"].values())>0
    assert abs(line["absorbed_W"][0]+sum(line["lead_absorbed_W"].values())-reference["absorbed_W"][0])<1e-15
    trial = hybrid_facet.drive(dict(sample,status="computed"),incident)
    assert abs(trial["balance_W"])<1e-15
    print(length,line["lead_absorbed_W"],line["absorbed_W"],line["balance_W"])

spec = dict(source="synthetic",samples=[[1190,3.4,.01],[1210,3.5,.02]])
lead = dict(guide=dict(p["right"],n_core=spec),k_clad=.003)
r = hybrid_band.solve(**dict(args,frequencies_Hz=["250e12","230e12"]),exterior_leads=dict(right=lead))
assert r["status"]=="partial" and r["samples"][1]["status"]=="unavailable_material"
assert r["tables"][0]["lead_material_indices"]["right"]==r["samples"][0]["materials"][0]["guide_index"]
with np.testing.assert_raises_regex(ValueError,"positive distance"):
    hybrid_band.solve(**dict(args,exterior_planes_nm=[-270,400]),exterior_leads=leads)

# Keep feed heat separate even when a lead is the only finite section.
sampled = dict(right=dict(k_core=.01,k_clad=.002,shape=[2,1,3],padding=[1,1],nodes=16),
               left=dict(k_core=.01,shape=[1,1,2],nodes=12))
for pieces in (p["layers"],[]):
    grid_report = hybrid_band.solve(**dict(args,parameters=dict(p,layers=pieces)),exterior_leads=sampled)
    saved = port_receiver.heat(report=grid_report,heat_fraction=.5,**request)
    assert len(saved["grids"])==len(pieces) and len(saved["lead_grids"])==2
    line = saved["receiver"]["lines"][0]
    assert abs(line["balance_W"])<1e-15
    for side,section in saved["covered_leads"].items():
        grid = saved["lead_grids"][side]
        lo = -270 if side=="left" else 400*len(pieces)
        hi = 0 if side=="left" else 1000
        assert abs(grid["origin_m"][2]-lo*1e-9)<1e-20
        assert abs(grid["spacing_m"][2]*grid["shape"][2]-(hi-lo)*1e-9)<1e-20
        assert abs(section["quadrature_delta_W"])<1e-15
        if side=="right":
            assert section["outside_W"]>0
        power = sum(grid["generation_W_m3"])*np.prod(grid["spacing_m"])*2
        assert abs(power+section["outside_W"]-line["lead_absorbed_W"][side])<1e-15
        print(side,lo,hi,power,section["outside_W"])
    missing = dict(request,lines=request["lines"]+[dict(frequency_Hz="210e12",incident=incident)])
    partial = port_receiver.heat(report=grid_report,heat_fraction=.5,**missing)
    assert partial["lead_grids"] is None and partial["covered_leads"]==saved["covered_leads"]
