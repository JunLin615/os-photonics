"""Gated Airy check, coupled HiGHS regions and independent drift controls."""
import json
import numpy as np
from os_photonics import film_lots, film_array

job = json.loads(json.dumps(film_lots.example()))
answer = film_lots.solve(**job)
assert answer["status"] == "conditional"
assert answer["attempted_cells"] == 4 and len(answer["cells"]) == 1
assert all(b["check"] == "inside" for b in answer["bands"].values())

# Check that the original physical coordinates satisfy the entire joint
# region, including both receiver calibrations. Neither injected batch
# coordinate is one of the interpolation knots.
truth = [-.5, .5, 1., 1.02, 2e-6, 2e-6, 1., .98, -2e-6, -2e-6]
normalized = [1.]
for x, (a, b), (low, high) in zip(truth, answer["prior"], answer["posterior"]):
    assert low < x < high and high-low < .1*(b-a)
    normalized.append((2*x-a-b)/(b-a))
assert np.max(np.array(answer["cells"][0]["inequalities"])@normalized) < 1e-13

# Independent one-layer Airy transmission evaluated at the two right
# endpoints contributing to the gate. The 4–7 us shutter includes 2 us
# of full power and 1 us of reduced illumination. Detector is 2 A/W.
for lot, x, clock in (("A", -.5, 25), ("B", .5, 75)):
    scale = 1.+.04*x
    solved = film_array.solve(**job["exposures"]["part"], process=dict(batch=dict(scale=scale)))
    charge = 0.
    for index, duration, powers in ((1, 2e-6, [.0016, .0004]), (2, 1e-6, [.00016, 0.])):
        for name, power in zip(("left", "right"), powers):
            delta = solved["history"][index]["patches"][name]["temperature_K"][0]-300
            n = 2+.1j+(.003+.001j)*delta
            z = np.exp(2j*np.pi*n*90*scale*(1+.0001*delta)/600)
            r = (1-n)/(1+n)
            charge += 2*duration*power*abs(z*(1-r*r)/(1-r*r*z*z))**2
    key = lot+"system"
    table = answer["tables"][key]
    i = int(x > 0)
    interpolated = sum(table["current_A"][i:i+2])/2
    assert abs(charge/3e-6-interpolated-table["midpoint_delta_A"][i]) < 1e-14
    raw = (charge+2e-6*3e-6)/(1-.0002*clock)
    lo, hi = answer["bands"][key]["charge_C"]
    assert lo < raw < hi
    print(lot, answer["posterior"][i], "charge_C", lo, raw, hi)

# Blind failure cannot reject inconvenient batch or drift coordinates.
blind = next(r for r in job["records"] if r["id"] == "Ablind")
blind["interval_A"] = [0., 1e-6]
failure = film_lots.solve(**job)
assert failure["bands"]["Ablind"]["check"] == "outside"
for field in ("posterior", "cells"):
    assert failure[field] == answer[field]
assert failure["bands"]["Asystem"] == answer["bands"]["Asystem"]

# Analytic raw bounds in the absence of drift standards. Freeze the batch
# via a constant process. The ratio is monotone in gain and offset.
job = film_lots.example()
job["lots"].pop("B")
job["lots"]["A"].update(axis=[["process", "batch", "scale", 0.]], knots=[-1., 1.])
job["records"] = [r for r in job["records"] if r.get("lot") == "A"]
job["records"][0]["interval_A"] = [0., 1.]
loose = film_lots.solve(**job)
current = loose["tables"]["Asystem"]["current_A"][0]
np.testing.assert_allclose(loose["bands"]["Asystem"]["interval_A"],
                           [(current-11e-6)/1.1, (current+11e-6)/.9], atol=1e-15, rtol=0)
job["records"][0]["interval_A"] = [1., 2.]
assert film_lots.solve(**job)["status"] == "empty_surrogate"
job["records"][1]["exposure"] = "coupon"
try:
    film_lots.solve(**job)
except ValueError as exc:
    assert "separate hot" in str(exc)
else:
    raise AssertionError("reused calibration exposure")
