"""Synthetic air/air transfer and calibrated dark/saturation controls."""
from math import isclose
from os_photonics import solve


def point(w, a, p, q):
    return dict(wavelength_nm=w, angle_deg=a, polarization=p, responsivity_A_per_W=q)


job = solve(dict(task="examples"))["coating_batch"]
job["candidates"] = [dict(id="open", stack=dict(substrate_n=1, layers=[]))]
job["calibration"].pop("specimens")
job["calibration"].pop("process")
job["calibration"]["observations"] = job["calibration"]["observations"][:1]
rows = [point(600, 30, "p", .5), point(600, -30, "s", 0),
        point(500, 30, "s", .25), point(600, 30, "s", 1)]
detector = dict(source="synthetic", response_table=dict(kind="synthetic", rows=rows),
                dark_A=.125, saturation_A=1.25, min_A=.99)
rays = [dict(wavelength_nm=w, angle_deg=a, polarization=p, power_W=1)
        for w, a, p in [(600, 30, "unpolarized"), (600, -30, "s"), (500, 30, "s")]]
job["bands"] = [dict(id="sum", quantity="T", rays=rays, detector=detector)]


def check(status):
    report = solve(job)["result"]
    product = report["products"][0]
    reading = product["bands"][0]["detector"]
    assert product["status"] == reading["status"] == status
    return reading


full = check("pass")
assert [x["row"] for x in full["samples"]] == [3, 0, 1, 2]
assert full["samples"][2]["current_A"] == 0
assert isclose(full["current_A"][0], 1) and isclose(full["raw_A"][1], 1.125)
detector["saturation_A"] = 1.1
assert check("fail")["saturation"] == "saturated"
rows.pop(0)
partial = check("unresolved")
assert partial["saturation"] == "possible" and partial["raw_A"][1] is None
assert partial["samples"][1]["current_A"] is None and isclose(partial["missing_W"], .5)
detector["missing_max_A_per_W"] = .1
assert check("fail")["saturation"] == "clear"
del detector["min_A"]
assert isclose(check("pass")["raw_A"][1], .925)
detector["dark_A"] = detector["saturation_A"]
assert check("fail")["saturation"] == "saturated"
for bad in [rows[0], point(700, 0, "s", -1), point(600, 0, "unpolarized", .1)]:
    rows.append(bad)
    try:
        solve(job)
    except ValueError:
        rows.pop()
        continue
    raise AssertionError(bad)
