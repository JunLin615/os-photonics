"""Reciprocal pair storage for a suspended two-material array above glass."""
from pathlib import Path
from runpy import run_path
import math
from os_photonics import order_process as process

s = run_path(str(Path(__file__).with_name("order_layout.py")))
job = dict(s["job"],support=dict(s["job"]["support"],max_cells=96))
# Compare each objective and absorption to the full ordered dyadic matrix.
packed = s["result"](process.patch(s["report"],**job,layout=[[None,"rim"]]))
for x,y in zip(packed["levels"],s["mixed"]["levels"]):
    for k in ("absorption_W","scattering_W","work_W"):
        assert math.isclose(x["finite"][k],y["finite"][k],rel_tol=1e-11)
for x,y in zip(packed["selected_W"]["upper"],s["mixed"]["selected_W"]["upper"]):
    assert math.isclose(x,y,rel_tol=1e-11)

s["model"]["nodes"][0]["materials"].update(air=1)
def suspended(name):
    tile = s["tile"]([name])
    tile["layers"].append(dict(thickness_nm=30,indices=[["air"]]))
    return tile
report = process.solve(model=s["model"],designs=dict(spot=suspended("g"),rim=suspended("b")),
                       scenarios=dict(nominal=[{},{}]),min_width_nm=20,min_depth_nm=20,
                       requirements=s["case"]["report"]["requirements"])
layout = [["rim"]*3,["rim",None,"rim"],["rim"]*3]
job.update(periods=[3,3],layout=layout)
small = s["result"](process.patch(report,**dict(job,support=s["job"]["support"])))
assert small["levels"][1]["status"]=="over_budget"
assert small["levels"][0]["finite"]["status"]=="power_unresolved"
job["support"]["feedback_rtol"] = 1e-11
archive = process.patch(report,**job)
row = s["result"](archive)
print(row["status"],row.get("selected_W"),row.get("reason"))
fine = row["levels"][1]["finite"]
print(fine["absorption_W"],fine["diagnostics"]["packed_bytes"])
assert row["status"]=="within_tolerance"
assert fine["diagnostics"]["packed_bytes"]==72*73*9*8
assert len(fine["sites"])==72 and len(fine["tiles"])==9
assert math.isclose(sum(t["absorption_W"] for t in fine["tiles"]),fine["absorption_W"],rel_tol=1e-12)
assert fine["mean_interior_W"]==fine["tiles"][4]["absorption_W"]>0
out = process.photocurrent(archive,source="synthetic",kind="synthetic",channels=dict(upper=s["detector"]))
assert out["designs"]["spot"]["status"]=="pass"
