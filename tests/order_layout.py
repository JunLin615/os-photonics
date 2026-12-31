"""A self-consistent heterogeneous patch must reproduce an explicit supercell."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process
import math

case = run_path(str(Path(__file__).with_name("order_substrate.py")))
model = case["model"]
model["nodes"][0]["materials"].update(b=[1.02,2e-5])
def tile(indices):
    return dict(period_nm=len(indices)*30,period_y_nm=30,
                layers=[dict(thickness_nm=30,indices=[indices])])
def screen(**designs):
    report = process.solve(model=model,designs=designs,scenarios=dict(nominal=[{}]),
                           min_width_nm=20,min_depth_nm=20,requirements=case["report"]["requirements"])
    assert report["shortlist"]==list(designs)
    return report

report = screen(spot=tile(["g"]),rim=tile(["b"]))
job = dict(case["job"],missing=[],objectives=dict(upper=dict(side="upper",na=1)),
           lines=[dict(case["line"],power_W=1e-12)],tolerance_W=1e-17)
archive = process.patch(report,**job,layout=[[None,"rim"]])
def result(a):
    return a["designs"]["spot"]["nominal"]["lines"][0]
mixed = result(archive)
single = result(process.patch(screen(spot=tile(["g","b"])),**dict(job,periods=[1,1])))
print(mixed["status"],single["status"],mixed.get("selected_W"))
assert mixed["status"]==single["status"]=="within_tolerance"
for a,b in zip(mixed["levels"],single["levels"]):
    assert len(a["finite"]["tiles"])==2 and len(b["finite"]["tiles"])==1
    assert math.isclose(a["finite"]["absorption_W"],b["finite"]["absorption_W"],rel_tol=1e-10)
for a,b in zip(mixed["selected_W"]["upper"],single["selected_W"]["upper"]):
    assert a>0 and math.isclose(a,b,rel_tol=1e-10)
detector = dict(window_A=[0,1e-12],tolerance_A=1e-12,dark_A=0,
                response=[dict(wavelength_nm=600,A_per_W=.5)])
out = process.photocurrent(archive,source="synthetic rim",kind="synthetic",channels=dict(upper=detector))
assert out["designs"]["spot"]["status"]=="pass"
for layout in ([[None,"bad"]],[["spot","rim"]],[[None]]):
    try:
        process.patch(report,**job,layout=layout)
    except ValueError:
        continue
    raise AssertionError("bad registration")
