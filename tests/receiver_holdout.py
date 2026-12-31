"""A held current distinguishes films without changing their fit membership."""
from math import isclose
from os_photonics import solve

job = solve(dict(task="examples"))["coating_batch"]
ray = dict(wavelength_nm=400, angle_deg=0, polarization="s", power_W=1,
           responsivity_A_per_W=.5)
h = dict(source="independent exposure", kind="synthetic", raw_A=.33, tolerance_A=.005)
meter = dict(source="synthetic chain", dark_A=.01, holdout=h)
band = dict(id="monitor", quantity="T", rays=[ray], detector=meter)
job["bands"] = [band]


def check(expected):
    result = solve(job)["result"]
    assert [x["id"] for x in result["products"]] == ["H150", "H300"]
    assert [x["status"] for x in result["products"]] == expected
    return [x["bands"][0]["detector"]["holdout"] for x in result["products"]]


a,b = check(["pass", "fail"])
assert isclose(b["residual_A"][0], .18)
h["raw_A"] = .51
check(["fail", "pass"])
band["uncovered_W"] = .1
check(["unresolved", "unresolved"])
meter["missing_max_A_per_W"] = .01
check(["fail", "pass"])
meter["saturation_A"] = .45
try:
    solve(job)
except ValueError:
    pass
else:
    raise AssertionError("numeric clipped observation was accepted")
meter["holdout"] = dict(source="limit only", kind="synthetic", saturated=True)
a,b = check(["fail", "fail"])
assert [a["agreement"], b["agreement"]] == ["fail","pass"]
assert "residual_A" not in b
