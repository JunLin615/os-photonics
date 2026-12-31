"""Conditional continuous contrast on a supported translated finite patch."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as op
import json

case = run_path(str(Path(__file__).with_name("order_substrate.py")))
report = op.continuous(model=case["model"],designs={"spot":case["design"]},
                       axes=dict(shift=[dict(dx_nm=30)]),steps=1,max_cases=3,
                       min_width_nm=20,min_depth_nm=20,
                       requirements=case["report"]["requirements"],
                       envelopes={"spot":[dict(slope_W=dict(shift=0),error_W=1e-17,
                                               source="translation symmetry and assumed solver error")]})
assert report["shortlist"]==["spot"]
archive = op.patch(report,**dict(case["job"],lines=[dict(case["line"],power_W=1e-12)]),
                   objectives=dict(x=dict(na=1.5,analyzer=[1,0,0]),y=dict(na=1.5,analyzer=[-1,0,0])))
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
600,0,0,1e-26,1e-26
600,1e-25,2e-26,6e-26,0
"""
channel = dict(standards_csv=csv,limit_A=2e-25,window_A=[0,2e-25],tolerance_A=1e-26)
contrast = dict(coefficients=dict(x=1,y=-1),window_A=[-1e-26,-2e-27],tolerance_A=1e-26)
error = dict(source="translation and assumed current error",slope_A=dict(shift=0),error_A=1e-28)
model = dict(channels=dict(x=error,y=error),contrasts=dict(Q=error))
def read(models):
    out = op.photocurrent(archive,channels=dict(x=channel,y=channel),contrasts=dict(Q=contrast),
                          source="synthetic switch",kind="synthetic",envelopes=models)
    json.dumps(out,allow_nan=False)
    return out["designs"]["spot"]
r = read(None)
assert r["sampled_status"]=="pass" and r["status"]=="unresolved"
models = dict(spot=model)
r = read(models)
print(r["continuous"])
assert r["status"]=="pass"
model["contrasts"]["Q"]=dict(error,slope_A=dict(shift=4e-27))
assert read(models)["status"]=="unresolved"
model["contrasts"]["Q"]=error
channel["standards_csv"]=csv.split("600,1")[0]
assert read(models)["status"]=="unresolved"
channel["standards_csv"]=csv
contrast["window_A"]=[1e-27,1e-26]
assert read(models)["status"]=="fail"
original = archive
archive = json.loads(json.dumps(original))
archive["designs"]["spot"]["nominal"]["status"]="unresolved"
assert read(models)["status"]=="unresolved"
for standard,reason in [(None,"missing_calibration"),(csv.replace("600","610"),"standard_outside_grid")]:
    channel["standards_csv"]=standard
    out = read(models)
    assert out["status"]=="unresolved"
    assert out["scenarios"]["nominal"]["channels"]["x"]["reason"]==reason
