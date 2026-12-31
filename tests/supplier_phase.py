"""Synthetic calibrated phase, direct power ranges and absent channels."""
from math import pi, isclose
from os_photonics import supplier_phase as sp, workflow, study

args = sp.example()
table = sp.records(**args)
s = dict(wavelength_nm=600, angle_deg=30, polarization="s", output="s", quantity="R",
         power_W=1., reference_sqrt_W=[.5,0])
p = dict(s, polarization="p", output="p")
rays = [s,p,dict(s,angle_deg=-30)]
result = sp.receive(table=table, rays=rays)
assert result["incident_W"] == {"paired":1,"no_phase":1,"no_power":1}
a,b,c = result["samples"]
assert a["fringe_W"][1]<1e-21 and a["phase"]["phase_rad"] == -pi
assert b["phase"] is None and isclose(b["fringe_W"][1],1) and b["fringe_W"][0]==0
assert c["fringe_W"] == [0,2.25]

job = dict(steps=[dict(id="record",call="supplier_phase.records",arguments=args),
                  dict(id="fringe",call="supplier_phase.receive",
                       arguments=dict(table={"$result":["record"]},rays=rays))],
           outputs={"$result":["fringe"]},spool_bytes=10000)
saved = study.record(dict(utility="workflow", arguments=job), source="synthetic")
assert saved["result"]["results"] == result
assert study.replay(saved,atol=0,rtol=0)["matches"]
spec = dict(table["spectrum"],resolved_outputs=True,rows=[
    dict(wavelength_nm=600,angle_deg=30,polarization="s",R_p=[.01,.98],T_s=[.75,.8])])
phase = table["phase"]
cross = dict(phase["rows"][0],output="p",error_rad=pi/3)
data = sp.register(spectrum=spec,phase=dict(phase,rows=phase["rows"]+[cross]))
assert data["unused_phase_rows"] == [0]
r = dict(s,output="p",reference_sqrt_W=[.3,0])
# x in [.1,.5], minimum at .3 inside. Maximum at .5, cos=-.5.
lo,hi = sp.receive(table=data,rays=[r])["fringe_W"]
assert lo==0 and isclose(hi,.19)
for bad in [dict(phase,side="back"),dict(phase,basis="lab"),dict(phase,planes="detector"),
            dict(phase,rows=[cross,cross]),dict(phase,specimen="witness")]:
    try:
        sp.register(spectrum=spec,phase=bad)
    except ValueError:
        continue
    raise AssertionError(bad)
print(result["incident_W"], lo, hi)
