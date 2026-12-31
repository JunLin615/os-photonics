"""Compare a fixed core with successive symmetric margins at fixed irradiance."""
from pathlib import Path
from runpy import run_path
import math
from os_photonics import order_process as process

s = run_path(str(Path(__file__).with_name("order_patch.py")))
model = s["model"]
model["nodes"][0]["materials"]["b"] = [1,2e-5]
def tile(material):
    return dict(period_nm=40,layers=[dict(thickness_nm=40,indices=[[material]])])
report = process.solve(model=model,designs=dict(spot=tile("g"),rim=tile("b")),
                       scenarios=dict(nominal=[{}]),min_width_nm=20,min_depth_nm=20,
                       requirements=s["report"]["requirements"])
job = dict(s["job"],rims=[dict(tile="rim",width=[1,0]),dict(tile=None,width=[1,0])],
           tolerance_W=1e-16,change_W=1e-19)
assert process.rings(report,**job,max_solves=11)["reason"]=="solve_budget"
out = process.rings(report,**job)
assert out["solves"]==12
row = out["designs"]["spot"]["nominal"][0]
print(row)
for i,archive in enumerate(out["archives"]):
    assert archive["job"]["missing"]==[[i+1,0]]
    line = archive["designs"]["spot"]["nominal"]["lines"][0]
    fine = line["levels"][1]
    assert math.isclose(fine["footprint_W"],(i+1)*s["line"]["power_W"])
    tiles = fine["finite"]["tiles"]
    assert tiles[i]["center_xy_nm"]==[-20,0]
    assert row["core_layer_W"][i][1]==[tiles[i]["absorption_W"],0]
    # In the dilute limit the first rim absorbs twice as much per tile.
    if i:
        assert math.isclose(tiles[i-1]["absorption_W"],2*tiles[i]["absorption_W"],rel_tol=1e-4)
assert all(change["status"]=="within_tolerance" for change in row["changes"])
