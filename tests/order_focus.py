"""Coherent glass-side background in the actual finite detector modes."""
from pathlib import Path
from runpy import run_path
import math
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_substrate.py")))
pupil = dict(source="synthetic",power_W=1e-6,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
receive = dict(source="synthetic",reference_sqrt_W=[1e-4,0],phase_rad=[0])
lower = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],receive=receive)
upper = dict(na=.7,side="upper",analyzer=[1,0,0],receive=receive)
line = dict(wavelength_nm=600,node_index=0,glass_pupil=pupil)
job = dict(case["job"],lines=[line],support=dict(feedback_steps=24,feedback_rtol=1e-11),
           objectives=dict(reflection=lower,disjoint=upper),tolerance_W=1e-12)
archive = process.patch(case["report"],**job)
row = archive["designs"]["spot"]["nominal"]
r = row["lines"][0]
print(r["status"],r.get("selected_W"),r.get("reason"))
assert row["status"]=="within_tolerance" and "periodic_W" not in row
for j,level in enumerate(r["levels"]):
    beam = level["finite"]["beam"]
    a,b = beam["receivers"]
    assert a["empty_W"]>0 and a["interference_W"]!=0
    assert b["empty_W"]==b["interference_W"]==0
    assert math.isclose(b["scattered_W"],r["selected_W"]["disjoint"][j])
    assert math.isclose(a["empty_W"]+a["scattered_W"]+a["interference_W"],r["selected_W"]["reflection"][j])
    assert math.isclose(beam["transmitted_W"]+beam["reflected_W"]+level["finite"]["absorption_W"],1e-6,rel_tol=1e-6)
channel = dict(window_A=[1e-12,1e-6],tolerance_A=1e-12,dark_A=0,
               response=[dict(wavelength_nm=600,A_per_W=.5)])
request = dict(source="synthetic",kind="synthetic",channels=dict(reflection=channel))
assert process.photocurrent(archive,**request)["designs"]["spot"]["status"]=="pass"
try:
    process.photocurrent(archive,**request,background=dict(reflection=[dict(wavelength_nm=600,blank_W=[0,1e-9])]))
except ValueError as exc:
    assert "already include" in str(exc)
else:
    raise AssertionError("double counted background")
# Scaling the illumination scales both arms, the external local oscillator stays fixed.
scaled = process.patch(case["report"],**dict(job,lines=[dict(line,glass_pupil=dict(pupil,power_W=2e-6))]))
for old,new in zip(r["levels"],scaled["designs"]["spot"]["nominal"]["lines"][0]["levels"]):
    a,b = [q["finite"]["beam"]["receivers"][0] for q in (old,new)]
    for k in ("empty_W","scattered_W","interference_W","signal_W"):
        assert math.isclose(2*a[k],b[k],rel_tol=1e-8)
empty = process.patch(case["report"],**dict(job,missing=[[0,0],[1,0]]))
assert empty["designs"]["spot"]["nominal"]["lines"][0]["reason"]=="empty_focus"
