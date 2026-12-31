"""Installed entry points, joint grades, passive bounds and bare plate control."""
import json
import math
import subprocess
import sys
from copy import deepcopy

from os_photonics import solve

task = "coating_batch"
job = solve(dict(task="guide", model=task))["example"]
assert solve(dict(task="catalog"))[task]["guide"] == "docs/coating_batch.md"
assert task in solve(dict(task="capabilities"))
out = solve([job])
assert json.loads(subprocess.check_output(
    [sys.executable, "-I", "-m", "os_photonics"],
    input=json.dumps([job]), text=True)) == out
report = out[0]["result"]
assert report["calibration"]["rejected"] == [{"index": 2, "violations": [0]}]
assert report["status"] == "none_pass"
rows = {x["id"]: x for x in report["products"]}
assert rows["H150"]["failed"] == ["signal"] and rows["H300"]["failed"] == ["pump"]
assert rows["H150"]["holdout"] == "pass" and rows["H300"]["holdout"] == "fail"
for band in report["ranges"]:
    lo, hi = band["fraction"]
    assert math.isclose(lo, .64) and math.isclose(hi, 1)
model = dict(rows["H150"]["model"], wavelength_nm=400, angle_deg=0, polarization="p")
assert math.isclose(solve(model)["result"]["R"], .36)

case = deepcopy(job)
case["calibration"]["observations"][1]["value"] = 0
case["bands"].pop()
mixed = solve(case)["result"]
assert mixed["status"] == "mixed" and mixed["pass"] == ["H150"]
assert next(x for x in mixed["products"] if x["id"] == "H150")["holdout"] == "fail"
case["calibration"]["observations"].pop()
pump = case["bands"][0]
pump["uncovered_W"] = .001
bounded = solve(case)["result"]
assert bounded["status"] == "unresolved"
assert all(p["holdout"] == "missing" for p in bounded["products"])
assert math.isclose(bounded["ranges"][0]["fraction"][0], .32)
pump["rays"] = []
assert solve(case)["result"]["ranges"][0]["fraction"] == [0, 1]

plate = dict(substrate_n=1.5, layers=[], substrate_thickness_nm=1e6, coherence=0)
case["candidates"] = [dict(id="plate", stack=plate)]
del case["calibration"]["specimens"], case["calibration"]["process"]
case["bands"] = [dict(job["bands"][1], quantity="R", min=.076, max=.077)]
control = solve(case)["result"]
assert control["status"] == "all_pass"
assert math.isclose(control["ranges"][0]["fraction"][0], 1/13)
assert control["products"][0]["model"]["task"] == "backside"
for bad in [dict(rays=[]), dict(uncovered_W=-1), dict(max=1.1), dict(quantity="phase")]:
    try:
        solve(dict(job, bands=[dict(job["bands"][0], **bad)]))
    except ValueError:
        continue
    raise AssertionError(bad)

# Site-specific process and holdout use one registered map.
case = deepcopy(job)
case["calibration"]["site_map"] = dict(
    source="synthetic strip", material_ids=["H"],
    points=[dict(id="edge", x_mm=1, y_mm=0, delta_nm=[-75])])
case["calibration"]["specimens"][1] = dict(
    id="part", source="edge", site="edge", use_product=True)
for band in case["bands"]:
    for ray in band["rays"]:
        ray["site"] = "edge"
local = solve(case)["result"]
assert local["candidate_ids"][local["products"][0]["index"]] == "H300"
assert local["calibration"]["rejected"][0]["site_violations"] == [{"site":"edge","indices":[0]}]
assert local["products"][0]["site_models"][0]["model"]["layers"][0]["thickness_nm"] == 225
assert math.isclose(local["calibration"]["scores"][0]["residuals"][1]["predicted"], 9/41)
for key in ("site", "material_ids"):
    bad = deepcopy(case)
    if key == "site":
        del bad["bands"][0]["rays"][0]["site"]
    else:
        bad["calibration"]["site_map"]["material_ids"] = ["L"]
    try:
        solve(bad)
    except ValueError:
        continue
    raise AssertionError(key)

# No product is to be assessed if every mapped part violates process.
case["calibration"]["process"][0]["min_nm"] = 250
rejected = solve(case)["result"]
assert rejected["status"] == "process_rejected"
assert rejected["ranges"] == rejected["products"] == rejected["fail"] == []
assert [x["id"] for x in rejected["exclusions"]] == ["H150", "H300", "H450"]
assert rejected["exclusions"][1]["site_violations"] == [{"site":"edge","indices":[0]}]
only = deepcopy(job)
only["calibration"]["observations"][0]["samples"][0]["wavelength_nm"] = 400
out = solve(only)["result"]
assert [(x["id"],x["reason"]) for x in out["exclusions"]] == [("H150","fit"), ("H450","process")]

# Equal incident watts at two wavelengths, different collection response.
case = deepcopy(job)
detector = dict(source="synthetic calibrated chain", min_A=.45)
def channel(w, q):
    return dict(wavelength_nm=w, polarization="s", angle_deg=0, power_W=.5,
                responsivity_A_per_W=q)
band = dict(id="signal", quantity="T", min=.8, detector=detector,
            rays=[channel(400,1),channel(600,0)])
case["bands"] = [band]
def readings():
    return {p["id"]:p["bands"][0] for p in solve(case)["result"]["products"]}
measured = readings()
assert all(x["power_status"] == "pass" for x in measured.values())
assert measured["H150"]["status"] == "fail" and measured["H300"]["status"] == "pass"
assert math.isclose(measured["H150"]["detector"]["current_A"][0],.32)
assert math.isclose(measured["H300"]["detector"]["current_A"][0],.5)
del band["rays"][1]["responsivity_A_per_W"], band["min"]
partial = readings()
assert partial["H150"]["detector"]["current_A"][1] is None
assert partial["H150"]["status"] == "unresolved" and partial["H300"]["status"] == "pass"
detector["missing_max_A_per_W"] = .1
band["uncovered_W"] = .1
bounded = readings()["H150"]
assert math.isclose(bounded["detector"]["missing_W"],.6)
assert math.isclose(bounded["detector"]["current_A"][1],.38)
assert bounded["status"] == "fail"
# At 1200 nm H150 is again quarter-wave. Keep the .8 floor unchanged.
del band["uncovered_W"]
band.update(min=.8, rays=[channel(400,1),channel(1200,0)])
dual = readings()["H150"]
assert math.isclose(dual["fraction"][0], .64) and dual["power_status"] == "fail"
