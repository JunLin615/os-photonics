"""Polarization ambiguity under a measured mean power constraint."""
from math import isclose
from os_photonics import solve
from os_photonics.study import record, replay

job = solve(dict(task="guide", model="supplier_receiver"))["example"]
spectrum = job["spectrum"]
band = job["bands"][0]
meter = band["detector"]
def check(status, lo, hi):
    result = solve(job)["result"]
    assert result["status"] == status
    reading = result["bands"][0]["detector"]
    a,b = reading["current_A"]
    assert isclose(a,lo) and (b is None if hi is None else isclose(b,hi))
    return reading

assert check("unresolved", .75, 1.125)["saturation"] == "possible"
spectrum["rows"].append(dict(wavelength_nm=600, angle_deg=30,
                             polarization="s", T=.8, abs_error_T=.01))
check("pass", .9675, .9825)
assert replay(record(job, source="synthetic"), atol=0, rtol=0)["matches"]
meter["response_table"]["rows"].pop()
reading = check("unresolved", .79, None)
assert isclose(reading["missing_W"][1], .71)
meter["missing_max_A_per_W"] = .5
# The upper objective cannot simultaneously take s=.81 and p=.71.
check("unresolved", .79, 1.155)
meter["min_A"] = 1.17
check("fail", .79, 1.155)
band["uncovered_W"] = .1
check("unresolved", .79, 1.205)
