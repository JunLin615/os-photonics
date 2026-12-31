"""Propagate absolute reference and reading errors through both receiver paths."""
from math import isclose
from os_photonics import solve
from os_photonics.detector_csv import calibrate

raw = (b"wavelength_nm,angle_deg,polarization,reference_W,raw_A,abs_error_W,abs_error_A\n"
       b"400,0,s,2,1.1,.2,.1\n400,0,p,2,1.96,.2,.1\n")
meter = calibrate(raw, source="synthetic", instrument="test", kind="synthetic",
                  dark_A=.1, saturation_A=2)
table = meter["response_table"]
assert table["rejected"][0]["reason"] == "possible_saturation"
q = table["rows"][0]["responsivity_A_per_W"]
assert isclose(q[0],.9/2.2) and isclose(q[1],1.1/1.8)
meter.update(min_A=.31, holdout=dict(source="test",kind="synthetic",raw_A=.42,tolerance_A=.01))
job = solve(dict(task="examples"))["coating_batch"]
job["bands"] = [dict(id="signal",quantity="T", detector=meter,
                     rays=[dict(wavelength_nm=400, angle_deg=0, polarization="s",power_W=1)])]
a,b = solve(job)["result"]["products"]
result = a["bands"][0]["detector"]
assert result["holdout"]["agreement"] == result["signal_status"] == "unresolved"
assert b["status"] == "fail"
assert all(isclose(.64*x,y) for x,y in zip(q,result["current_A"]))

job = solve(dict(task="examples"))["supplier_receiver"]
rows = job["bands"][0]["detector"]["response_table"]["rows"]
rows[0]["responsivity_A_per_W"] = [.1,1]
# At the low end s is less sensitive than p, at the high end more sensitive.
lo, hi = solve(job)["result"]["bands"][0]["detector"]["current_A"]
assert isclose(lo,.225) and isclose(hi,1.125)
for bad in ([2,1],[-1,.2],[1]):
    rows[0]["responsivity_A_per_W"] = bad
    try:
        solve(job)
    except ValueError:
        continue
    raise AssertionError(bad)
