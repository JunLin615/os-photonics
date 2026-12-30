"""Portable calibration record, including missing dependency and budget outcomes."""
from os_photonics.utilities import guide
from os_photonics.clock_report import solve
from importlib.util import find_spec
import json
import subprocess
import sys

case = guide("clock_report")["example"]
r = solve(**case)
cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.clock_report"],
                              input=json.dumps(case).encode())
assert json.loads(cli) == r
if find_spec("numpy") is None:
    assert r == dict(status="missing_dependency", package="numpy", prediction_K=None)
else:
    import numpy as np
    from os_photonics.cooling_points import observe
    assert r["status"] == "outer" and r["witness"] is not None
    assert r["offset"][0] <= 0 <= r["offset"][1]
    assert r["multiplier"][0] <= 1 <= r["multiplier"][1]
    assert solve(**dict(case, multiplier=[2., 3.]))["status"] == "incompatible"
    full = solve(**dict(case, max_nodes=1, include_boxes=True))
    assert full["status"] == "budget" and full["boxes"]
    for record in (full, r):
        actual = observe(**case["geometry"], **case["forecast"])
        lo, hi = np.moveaxis(record["prediction_K"], -1, 0)
        assert np.all((lo <= actual["rise_K"]) & (actual["rise_K"] <= hi))
    w = r["witness"]
    f = 1+w["offset"]
    t = case["training"]
    v = observe(**case["geometry"], offsets_s=np.array(t["offsets_s"])*f,
                history=np.array(t["history"])*[f, f, 1.], gates=np.array(t["gates"])*f)
    lo, hi = np.moveaxis(case["bands_K"], -1, 0)
    assert np.all((lo <= v["rise_K"]*w["multiplier"]) & (v["rise_K"]*w["multiplier"] <= hi))

    fixed = {key: [1., 1.] for key in ("conductivity", "capacity", "power", "clock",
                                       "lifetime", "decay")}
    for speed in (1., 1.003):
        material = dict(fixed, forecast_clock=[speed, speed])
        request = dict(case, material=material, include_boxes=True, max_nodes=1)
        record = solve(**request)
        cli = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.clock_report"],
                                      input=json.dumps(request).encode())
        assert json.loads(cli) == record and record["status"] == "budget"
        t = case["forecast"]
        v = observe(**case["geometry"], offsets_s=np.array(t["offsets_s"])*speed,
                    history=np.array(t["history"])*[speed, speed, 1.], gates=np.array(t["gates"])*speed)
        lo, hi = np.moveaxis(record["prediction_K"], -1, 0)
        assert np.all((lo <= v["rise_K"]) & (v["rise_K"] <= hi))
        assert record["projections"][0]["external"] == [speed-1, speed-1, 1., 1.]
    assert solve(**case, material=fixed)["status"] == "outer"
    assert solve(**case, material=dict(fixed, lifetime=[2., 2.]))["status"] == "incompatible"
    assert solve(**case, material=dict(fixed, forecast_clock=[2., 2.]))["status"] == "unsupported"
