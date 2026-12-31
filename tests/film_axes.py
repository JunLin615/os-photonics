"""Synthetic hot lots, independent field and predictive design checks."""
from copy import deepcopy
from functools import lru_cache
import json
from unittest.mock import patch
import numpy as np

from os_photonics import film_array, film_lots, film_readings

job = film_lots.axes_example()
# Import acquisition data separately from held roles and forward calculations.
plan, targets = [], []
log = ["id,receiver,acquisition,clock_s,current_A,half_width_A"]
for row in deepcopy(job["records"]):
    if row["kind"] == "target":
        targets.append(row)
        continue
    low, high = row.pop("interval_A")
    log.append(f'{row["id"]},{row["receiver"]},run-{row["id"]},{row.pop("clock_s")},'
               f'{(low+high)/2},{(high-low)/2}')
    del row["source"], row["kind"]
    plan.append(row)
job["records"] = film_readings.ingest(plan, "\n".join(log), kind="synthetic",
                                     source="synthetic clock", permission="example") + targets
with np.testing.assert_raises_regex(ValueError, "max_cells"):
    film_lots.solve(**dict(job, max_cells=31))
bad = deepcopy(job)
bad["records"][0]["acquisition"] = bad["records"][1]["acquisition"]
with np.testing.assert_raises_regex(ValueError, "acquisition"):
    film_lots.solve(**bad)
original = film_lots._trajectory


@lru_cache(None)
def cache(e, s):
    return original(json.loads(e), json.loads(s))


def cached(exposure, scenario):
    return cache(json.dumps(exposure), json.dumps(scenario))


with patch.object(film_lots, "_trajectory", cached):
    report = film_lots.solve(**job)
    assert report["status"] == "conditional" and report["attempted_cells"] == 32
    assert report["followup"]["recommended"] == ["real", "imag"]
    assert [r["score"] for r in report["followup"]["scores"]] == [0., 1., 1.]
    print("cells", len(report["cells"]), "posterior", report["posterior"][:3])
    # Perturb blind values while widening a separate prospective readout.
    changed = deepcopy(job)
    for row in changed["records"]:
        if row["split"] == "blind":
            row["interval_A"] = [1., 2.]
    other = film_lots.solve(**changed)
    assert other["bands"]["Ablind"]["check"] == "outside"
    for key in ("posterior", "cells", "followup"):
        assert other[key] == report[key]
    changed["records"][-1]["half_width_A"] = 9e-6
    score = film_lots.solve(**changed)["followup"]["scores"][-1]
    assert score["separated"] == [["low", "high"]] and score["score"] == 3/11
    print("wider quadrature readout", score["score"])
    # Original coarse mesh fails unchanged absolute budgets.
    coarse = deepcopy(job)
    coarse["lots"]["A"]["knots"]["thickness"] = [-1., 0., 1.]
    failed = film_lots.solve(**coarse)
    assert failed["status"] == "midpoint_mismatch" and failed["midpoint_failures"] == ["Ahot", "imag"]
    assert not failed["followup"]["recommended"]
    for key in failed["midpoint_failures"]:
        print(key, "coarse delta A", max(map(abs, failed["tables"][key]["midpoint_delta_A"])))

# Check all normalized process and meter coordinates at an injected point.
truth = [-.5, 0., .5, 1., 1.02, 2e-6, 2e-6, 1., .98, -2e-6, -2e-6]
point = [1.]+[(2*x-a-b)/(b-a) for x, (a, b) in zip(truth, report["prior"])]
assert any(np.max(np.asarray(c["inequalities"])@point) < 1e-13 for c in report["cells"])
# Airy with the hot temperature, applied to one patch and a constant reference.
index = report["meshes"]["A"]["nodes"].index([-.5, 0.])
hot = film_array.solve(**job["exposures"]["coupon"], process=dict(batch=dict(scale=.98)))
for name, ref in (("direct", 0.), ("real", .02), ("imag", .02j)):
    current = 0.
    for step in hot["history"][:2]:
        delta = step["patches"]["left"]["temperature_K"][0]-300
        n = 2+.1j+(.003+.001j)*delta
        z = np.exp(2j*np.pi*n*105*.98*(1+.0001*delta)/600)
        r = (1-n)/(1+n)
        current += abs(.04*z*(1-r*r)/(1-r*r*z*z)+ref)**2  # 2 A/W, half exposure
    assert abs(report["tables"][name]["current_A"][index]-current) < 1e-14
    print(name, "Airy A", current)
