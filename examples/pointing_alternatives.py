"""One fixed pair of synthetic readings under different angular calibrations."""
from os_photonics import solve
import json

examples = solve({"task": "examples"})
cases = [dict(pointing_y_deg=.12), dict(pointing_y_deg=[.12, -.12])]
angular = solve(dict(examples["angularpair"], offsets=cases))["result"]
base = examples["linepowers"]
regions = [solve(base)["result"]]
for offset in angular["offsets"]:
    observations = [dict(row, response=m, response_error=e) for row, m, e in
                    zip(base["observations"], offset["matrix"], offset["sampled_change"])]
    region = solve(dict(base, observations=observations))["result"]
    print(json.dumps(dict(pointing=offset["pointing_y_deg"],
                          optical_status=offset["optical_status"],
                          power_mW=region.get("powers_mW"), reason=region.get("reason"))))
    regions.append(region)
nominal, common, opposite = regions
assert nominal["powers_mW"][1][1] < .049
assert .147 < common["powers_mW"][1][0] < .149
assert .181 < common["powers_mW"][1][1] < .182
assert opposite["reason"] == "empty_or_degenerate_region"
