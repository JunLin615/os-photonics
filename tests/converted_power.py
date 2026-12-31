"""Conversion, absent inputs, shared passive headroom and detector coverage."""
from math import isclose
from os_photonics import solve

job = solve(dict(task="examples"))["supplier_receiver"]
s = dict(wavelength_nm=600, angle_deg=30, polarization="s",
         R_s=[.2,.2], T_s=[.1,.7], T_p=[.3,.6])
p = dict(wavelength_nm=600, angle_deg=30, polarization="p", T_s=[1,1])
job["spectrum"].update(resolved_outputs=True, rows=[s,p])
band = job["bands"][0]
detector = band["detector"]
detector["saturation_A"] = 2
band["min"] = .6

def evaluate(status, low, high):
    answer = solve(job)["result"]
    assert answer["status"] == status
    row = answer["bands"][0]
    a,b = row["detector"]["current_A"]
    assert isclose(a,low) and (b is None if high is None else isclose(b,high))
    return row

# 1 W per input. For s incidence, maximize at T_s=.5 and T_p=.3.
r = evaluate("pass",1.175,1.575)
assert all(isclose(x,y) for x,y in zip(r["power_W"],[1.4,1.8]))
assert r["detector"]["samples"][1]["outputs"][0]["recorded_fraction"] == [1,1]
job["spectrum"]["rows"].pop()
assert evaluate("unresolved",.175,1.575)["absent_condition_W"] == 1
job["spectrum"]["rows"].append(p)
detector["response_table"]["rows"].pop()
assert evaluate("unresolved",1.1,None)["detector"]["samples"][0]["outputs"][1]["row"] is None
detector["missing_max_A_per_W"] = .25
evaluate("pass",1.1,1.575)
s["R_p"] = [.6,.6]
try:
    solve(job)
except ValueError:
    pass
else:
    raise AssertionError("inconsistent passive minima")
