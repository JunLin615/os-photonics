"""Exchange thickness error patterns, then audit every four-layer corner."""
import json
from os_photonics import solve


def target(name, direction, limit, waves):
    return dict(id=name, quantity="R", direction=direction, limit=limit, weight=1,
                reduction="mean", samples=[dict(wavelength_nm=w, angle_deg=30,
                                                weight=1, polarization="s") for w in waves])


layers = [dict(n=n, thickness_nm=d, bounds_nm=[45, 125])
          for n, d in zip([2.1, 1.4]*2, [64, 104, 72, 92])]
query = dict(task="refine", source="synthetic mirror", quantum_nm=.25, max_evaluations=40,
             stack=dict(substrate_n=1.5, layers=layers),
             targets=[target("mirror", "max", .2, [410, 532, 660]),
                      target("signal", "min", .18, [780])],
             holdout_targets=[target("nearby", "min", .18, [750, 810])],
             exchange=dict(layer_radius_nm=[4]*4, rounds=3, corner_audit=True))
result = solve(query)["result"]
assert result["history"][0]["added"]["delta_nm"] == [4, -4, -4, -4]
assert len(result["scenarios"]) == 16
assert result["scores"][2] > result["scores"][1]+.005
print(json.dumps(dict(corner_scores=result["scores"], selected=result["selected"],
                      binding=result["training"]["binding"], holdout=result["holdout"]["binding"])))

for name in ("targets", "holdout_targets"):
    check = solve(dict(task="marginbound", source=query["source"], stack=result["stack"],
                       targets=query[name], layer_radius_nm=[4]*4, tolerance=2e-5,
                       max_boxes=512))["result"]
    lower, upper = check["minimum_margin"]
    if name == "targets":
        assert .15269 < lower <= result["training"]["binding"]["score"] <= upper < .15272
    print(json.dumps(dict(process=name, interval=[lower, upper], boxes=check["visited"],
                          decision=check["decision"], status=check["status"])))
