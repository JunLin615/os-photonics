"""Independent gated sums, Jones interference and lifted phase interpolation."""
from math import isclose,pi
from tempfile import TemporaryDirectory
from pathlib import Path
from os_photonics import supplier_band as sb, supplier_blocks as store

case = sb.example()
case.update(gains=dict(g=[1,1]),observations=[],blocks=1,refine=True)
case["rays"][1]["duration_s"] = .002
m = dict(gain="g",band="monitor")
case["meters"] = [dict(m,reading_C=[1e-8]*2,gate_s=[.001,0]),dict(m,reading_A=[26e-6]*2)]
out = sb.solve(**case)
print(out["bands"])
assert all(isclose(x,42e-9) for x in out["bands"]["monitor"]["charge_C"])
assert sb.solve(**dict(case,meters=case["meters"]+[dict(m,reading_C=[0,41e-9])]))["status"]=="incompatible"

case.update(rays=case["rays"][:1],meters=[dict(m,reading_A=[0,.01])],blocks=32)
ray = case["rays"][0]
ray.update(incident_sqrt_W=dict(s=[1,0],p=[1,0]),R_A_W=1.)
table = case["table"]
rows = table["spectrum"]["rows"] = []
phases = table["phase"]["rows"] = []
for p in "sp":
    pt = dict(wavelength_nm=532,angle_deg=44,polarization=p)
    rows.append(dict(pt,R_s=[.25]*2,R_p=[0]*2,T_s=[0]*2,T_p=[0]*2))
    phases.append(dict(pt,phase_rad=0,error_rad=pi if p=="p" else 0,output="s",quantity="R",extra_opl_nm=0))
out = sb.solve(**case)
assert out["excluded"]>0 and out["blocks"]
assert all(min(map(abs,b["phase_rad"][4]))>2.8 for b in out["blocks"])
with TemporaryDirectory() as tmp:
    job = dict(case=case,depth=2,directory=tmp)
    assert store.resume(**job,indices=[1,3])["written"]==2
    try:
        store.collect(**job)
        assert False
    except FileNotFoundError:
        pass
    assert store.resume(**job)==dict(written=2,reused=2)
    assert store.collect(**job)["bands"]["monitor"]["current_A"]==[0,.01]
    assert store.read(**job,index=2)["prefix"]=="10"
    Path(tmp,"part-2.json").write_text("{}")
    try:
        store.resume(**job)
        assert False
    except (ValueError,KeyError):
        pass

case.update(meters=[],blocks=1)
ray.update(wavelength_nm=550,angle_deg=45)
for w in [532,568]:
    for t in [44,46]:
        if (w,t)==(532,44):
            continue
        rows.append(dict(rows[0],wavelength_nm=w,angle_deg=t))
        phases.append(dict(phases[0],wavelength_nm=w,angle_deg=t))
patch = dict(quantity="R",output="s",polarization="s",wavelength_nm=[532,568],
             angle_deg=[44,46],turns=[0,0,1,1],error_fraction=.01,error_rad=.05,source="synthetic")
case.update(patches=[patch])
b = sb.solve(**case)["blocks"][0]
assert b["interpolated"][0]["fraction"]==[.24,.26]
assert b["interpolated"][0]["phase"]==dict(phase_rad=pi,error_rad=.05)
assert len(b["rays"][0]["no_power"])==7
ray.update(angle_deg=47)
assert len(sb.solve(**case)["blocks"][0]["rays"][0]["no_power"])==8
