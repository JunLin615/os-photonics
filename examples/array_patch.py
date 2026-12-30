"""Compare a synthetic pattern and send its finite model to a receiver."""
import json
from os_photonics import solve

request = solve(dict(task="guide", model="array_patch"))["example"]
cases = [dict(request, periods=[n, n]) for n in (1, 2, 3)]
for calculation in solve(cases):
    result = calculation["result"]
    summary = dict(periods=calculation["input"]["periods"], status=result["status"],
                   periodic_W=result["periodic"]["absorption_W"])
    if result["status"] == "computed":
        finite = result["finite"]
        summary.update(finite_W=finite["absorption_W"], edge_W=finite["mean_edge_W"],
                       interior_W=finite["mean_interior_W"])
        receiver = solve(dict(task="cubereceiver", device=result["finite_model"],
                              axis=[0, 0, 1], x_axis=[1, 0, 0], distance_m=.1,
                              size_m=[.00002, .00002], nodes=4,
                              irradiance_W_m2=request["irradiance_W_m2"]))["result"]
        summary["receiver_status"] = receiver["status"]
        if receiver["status"] == "computed":
            summary["scattered_mode_W"] = receiver["mode_W"]
    print(json.dumps(summary, allow_nan=False))
