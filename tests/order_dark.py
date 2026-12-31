"""Fit raw dark-field standards, retaining the dependence of gain on dark."""
from pathlib import Path
from runpy import run_path
import json
import math
from os_photonics import order_process as op

case = run_path(str(Path(__file__).with_name("order_objectives.py")))
archive = case["archive"]
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
600,0,0,1e-26,1e-26
600,1e-25,2e-26,6e-26,0
"""
channel = dict(standards_csv=csv,limit_A=2e-25,window_A=[0,2e-25],tolerance_A=1e-26)
def read(**options):
    out = op.photocurrent(archive,channels={"high":dict(channel,**options)},
                          source="simulated standards",kind="synthetic")
    json.dumps(out,allow_nan=False)
    return out["designs"]["spot"]["scenarios"]["nominal"]["channels"]["high"]
r = read()
print(r)
assert r["status"]=="pass"
for pair,p in zip(r["current_ranges_A"],case["p"]):
    # Total power 3p above 1.2e-25 W. Both extrema use a single shared
    # dark with corresponding gain, not independent marginal limits.
    assert 3*p>1.2e-25
    assert math.isclose(pair[0],2e-26+3*p/3)
    assert math.isclose(pair[1],3*p*.75)
assert read(window_A=[0,8e-26])["status"]=="unresolved"
assert read(window_A=[0,1e-26])["status"]=="fail"
assert read(tolerance_A=0)["reason"]=="mesh"
assert read(window_A=[0,8e-26],limit_A=8e-26)["reason"]=="possible_overload"
assert read(standards_csv=csv+"600,0,0,3e-26,0\n")["reason"]=="inconsistent_standards"
assert read(standards_csv=csv+"600,0,0,3e-25,0\n")["reason"]=="possible_reference_overload"
assert read(standards_csv=csv.split("600,1")[0])["reason"]=="missing_gain_standard"

# Independent two-wavelength algebraic fixture. d + 2 max(1.5-d,1-d/4)
# has its minimum at d=2/3. The second wavelength contributes (4-d)/4.
archive = dict(job=dict(objectives={"high":{}},lines=[dict(wavelength_nm=w) for w in [600,700]]),
               status="computed",designs={"spot":{"nominal":dict(status="within_tolerance",
               lines=[dict(selected_W={"high":[p,p]}) for p in (2,1)])}})
standards = csv.splitlines()[0]+"\n600,1,0,3,1.5\n600,4,0,6,2\n700,4,0,4,0\n"
r = read(standards_csv=standards,window_A=[0,10],limit_A=10)
assert math.isclose(r["current_ranges_A"][0][0],19/6)
