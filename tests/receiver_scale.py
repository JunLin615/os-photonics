"""One illumination control for all surviving products and bands."""
from math import isclose
from os_photonics import solve

job = solve(dict(task="examples"))["coating_batch"]
job["source_scale"] = [.1,4]
def band(name, w, **limits):
    ray = dict(wavelength_nm=w, angle_deg=0, polarization="s", power_W=1, responsivity_A_per_W=1)
    return dict(id=name,quantity="T",rays=[ray],detector=dict(source="test",**limits))

a = band("signal",400,min_A=.8)
b = band("reference",600,dark_A=.25,saturation_A=1.75)
job["bands"] = [a,b]
def plan(status):
    report = solve(job)["result"]["source_scale"]
    assert report["status"] == status
    return report

result = plan("guaranteed")["guaranteed"]
assert result["lower_limit"]["product"] == "H150"
assert result["upper_limit"]["band"] == "reference"
assert result["upper_open"]
assert all(isclose(x,y) for x,y in zip(result["interval"],[1.25,1.5]))
job["source_scale"] = [1.5,2]
plan("infeasible")
job["source_scale"] = [.1,4]
del b["rays"][0]["responsivity_A_per_W"]
assert plan("unresolved")["outer"]["interval"][1] == 4
b["detector"]["missing_max_A_per_W"] = .5
assert isclose(plan("guaranteed")["guaranteed"]["interval"][1],3)
a["min"] = .8
plan("infeasible")

job = solve(dict(task="examples"))["supplier_receiver"]
job["source_scale"] = [.1,4]
result = plan("unresolved")
assert result["outer"]["upper_open"]
job["bands"][0]["detector"]["min_A"] = .6
lo,hi = plan("guaranteed")["guaranteed"]["interval"]
assert isclose(lo,.8) and isclose(hi,1.1/1.125)
