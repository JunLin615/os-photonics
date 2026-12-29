"""Pick two follow-ups before using a separate synthetic product record."""
import json
from os_photonics import solve

case = solve(dict(task="examples"))["feasible"]
case["bounds"].update(thickness_nm=[100, 500], offset_nm=[-1, 1])
case.update(resolution=dict(n=.006, thickness_nm=.6, witness_scale=.003, offset_nm=.55),
            max_boxes=16384)
fit, held = case["observations"]
held["samples"][0]["wavelength_nm"] = 520
held["value"] = solve(dict(task="film", substrate_n=1, wavelength_nm=520,
                           polarization="s", layers=[dict(n=2, thickness_nm=300)]))["result"]["R"]
for w in (400, 900, 600):
    case["observations"].append(dict(id=f"p{w}", split="probe", source="synthetic",
        instrument="ideal", specimen="p", kind="synthetic", quantity="R", abs_error=.01,
        samples=[dict(weight=1, wavelength_nm=w+i, angle_deg=0, polarization="s")
                 for i in (-2, 0, 2)]))

for count in (1, 2):
    result = solve(dict(case, plan=dict(count=count)))["result"]
    assert result["status"] == "covered"
    plan = result["design"]
    assert all(g["inside"] for g in plan["groups"])
    assert result["predictions"][0]["overlap"]
    if count == 1:
        assert plan["selected"] is None
    else:
        assert plan["selected"] == ["p400", "p900"] and plan["margin"] > .25
    print(json.dumps(dict(count=count, visited=result["visited"], selected=plan["selected"],
                          margin=plan["margin"], regions=[g["thickness_nm"] for g in plan["groups"]])))
