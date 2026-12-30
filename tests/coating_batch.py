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
