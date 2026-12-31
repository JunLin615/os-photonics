"""Conditional held-source maximum against an exact one-cell trajectory."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.yee3d import train

data = runpy.run_path(str(Path(__file__).with_name("yee_train.py")))
limit = dict(source="synthetic endpoint assumption",sample_error_K=.01,max_K=500)
for key,feedback in [("result",False),("dynamic",True)]:
    kwargs = dict(data["request"],feedback=feedback,sample_s=data["samples"] if feedback else [])
    out = train(**kwargs,peak_limit=limit)
    check = out["conditional_peak"]
    # Each constant forcing segment is monotone in a single cell. The
    # analytic exponential endpoint recurrence in yee_train checks all knots.
    peak = data[key]["sampled_peak_K"]
    lo,hi = check["range_K"]
    print(feedback,lo,peak,hi)
    assert check["status"]=="pass" and lo<=peak<=hi and hi-peak<.02
    for bound,status in [(peak,"unresolved"),(peak-1,"fail")]:
        case = train(**kwargs,peak_limit=dict(limit,max_K=bound))
        assert case["conditional_peak"]["status"]==status
    partial = train(**dict(kwargs,valid_K=[290.,300.01]),peak_limit=limit)
    assert partial["status"]=="temperature_out_of_range" and "conditional_peak" not in partial
with np.testing.assert_raises(ValueError):
    train(**dict(kwargs,thermal=dict(kwargs["thermal"],faces={"x-":dict(flux_W_m2=1.)})),peak_limit=limit)
