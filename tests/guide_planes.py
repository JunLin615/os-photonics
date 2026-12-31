"""Fixed laboratory receivers across cutoff, lead beating and axial growth."""
import cmath
import math
import numpy as np
from os_photonics import hybrid_band, hybrid_facet, hybrid_heat, port_receiver
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
planes = [-370,1090]
args = dict(parameters=p,frequencies_Hz=["280e12","250e12"],min_overlap=.9,
            source="synthetic",exterior_planes_nm=planes)
p["layers"] = [dict(guide=dict(p["left"],core_nm=[390,210]),length_nm=400,shape=[2,2,2],k_core=.01)]
waves = dict(left=[[[.96,0],[0,.28]]],right=[[[0,.96],[.28,0]]])
report = hybrid_band.solve(**args,project_waves=waves)
assert report["status"]=="solved"
incident = [[.01,0],[0,.003]]
request = dict(source="synthetic",channels=["left0","right0"],reference_planes_nm=planes,
               phase="exp(-iwt)",power_unit="W",lines=[dict(frequency_Hz=f,incident=incident)
                                                        for f in args["frequencies_Hz"]])
data = port_receiver.heat(report=report,heat_fraction=.7,**request)
heat = np.zeros(8)
for n,row,line in zip([4,2],report["samples"],data["receiver"]["lines"]):
    wave = row["wavelength_nm"]
    full = hybrid_facet.solve(**p,wavelength_nm=wave)["fine"]
    assert len(full["ports"])==n and row["facet_planes_nm"]==[0,400]
    def lead(port):
        d = 370 if port["side"]=="left" else 690
        return cmath.rect(1,2*math.pi*d*port["n_eff"]/wave)
    phase = np.array(list(map(lead,full["ports"])))
    np.testing.assert_allclose([complex(*v) for v in row["native_lead_phase"]],phase)
    t = np.array([[complex(*v) for v in r] for r in row["local_from_reference"]])
    native = phase*(t @ [.01,.003j])
    inputs = np.column_stack((native.real,native.imag)).tolist()
    result = hybrid_facet.drive(full,inputs)
    heat += hybrid_heat.grid(full,inputs,index=0,heat_fraction=.7)["heat_W"]
    outgoing = phase*np.array([complex(*z) for z in result["outgoing_sqrt_W"]])
    selected = t.conj().T @ outgoing
    np.testing.assert_allclose([complex(*z) for z in line["outgoing"]],selected,atol=1e-16)
    other = np.array([[complex(*z) for z in r["S"]] for r in row["other_guided"]])
    np.testing.assert_allclose(other @ [.01,.003j],outgoing-t @ selected,atol=1e-16)
    for side in ("left","right"):
        np.testing.assert_allclose(line["radiation_W"][side],result["radiation_W"][side],atol=1e-18)
    np.testing.assert_allclose(line["absorbed_W"],result["absorbed_W"])
    assert abs(line["balance_W"])<1e-15
    print(n,line["balance_W"],sum(line["other_guided_W"].values()))
np.testing.assert_allclose(data["covered_sections"][0]["heat_W"],heat,atol=1e-20,rtol=1e-12)
with np.testing.assert_raises_regex(ValueError,"planes"):
    port_receiver.solve(report=report,**dict(request,reference_planes_nm=[0,400]))
with np.testing.assert_raises_regex(ValueError,"exterior"):
    hybrid_band.solve(**dict(args,exterior_planes_nm=[0,399]))

# In a uniform guide the internal boundary has no physical effect.
# Its displacement changes the outgoing lead length by the opposite amount.
p["layers"] = [dict(guide=p["left"],length_nm=400,shape=[1,1,1])]
args.update(frequencies_Hz=["250e12"])
cold = hybrid_band.solve(**args)
mapping = hybrid_heat.assemble(report=cold,heat_fraction=1,keep_weights=True,
    target=dict(frame="bench",origin_m=[-5e-7,-5e-7,0],shape=[1,1,1],spacing_m=[1e-6]*3),
    **dict(request,lines=request["lines"][1:]))
hot = hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=[350],
    materials=[dict(reference_K=300,valid_K=[300,400],dn_dK=0,dk_dK=0)],
    expansion_per_K=[[0,0,.001]])["report"]
for model,length in ((cold,400),(hot,420)):
    row = model["samples"][0]
    assert row["reference_planes_nm"]==planes and row["facet_planes_nm"]==[0,length]
    expected = cmath.rect(1,math.tau*1460*row["ports"][0]["n_eff"]/row["wavelength_nm"])
    error = abs(complex(*row["S"][1][0])-expected)
    print(length,error)
    assert error<1e-10
