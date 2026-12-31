"""The independent holdout must never prune a design during screening."""
from pathlib import Path
from runpy import run_path

from os_photonics import order_process
from os_photonics.utilities import guide

inputs = run_path(str(Path(__file__).resolve().parents[1]/"examples/grating_process.py"))["inputs"]()
out = order_process.solve(**inputs)
assert out["shortlist"]==["half","narrow"]
assert out["records"]["wide"]["biased"]["status"]=="process_violation"
assert [q[0]["comparison"]["status"] for q in out["validation"].values()]==["pass","fail"]
inputs["holdouts"] = []
assert order_process.solve(**inputs)["shortlist"]==out["shortlist"]
model = guide("order_bank")["example"]
cell = model.pop("geometry")
inputs.update(model=model,designs={"L":cell},scenarios={"test":[dict(dx_nm=15,dy_nm=-5)]})
check = inputs["requirements"][0]
check["receiver"].update(half_angle_deg=90,lines=[
    dict(wavelength_nm=600,angle_deg=19,azimuth_deg=31,power_W=.001,jones=[[1,0],[0,0]])])
assert order_process.solve(**inputs)["shortlist"]==["L"]
check["receiver"]["lines"][0]["angle_deg"] = 20
assert order_process.solve(**inputs)["records"]["L"]["test"]["status"]=="unresolved"
