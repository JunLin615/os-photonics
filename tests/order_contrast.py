"""Switch analyzer states on one calibrated detector without independent gain errors."""
from pathlib import Path
from runpy import run_path
import math
from os_photonics import order_process as op

case = run_path(str(Path(__file__).with_name("order_objectives.py")))
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
600,0,0,1e-26,1e-26
600,1e-25,2e-26,6e-26,0
"""
channel = dict(standards_csv=csv,limit_A=2e-25,window_A=[0,2e-25],tolerance_A=1e-26)
def read(**options):
    spec = dict(coefficients={"x":1,"y":-1},window_A=[-3e-26,-8e-27],tolerance_A=1e-26)
    result = op.photocurrent(case["archive"],source="common synthetic standards",kind="synthetic",
                            channels={"x":channel,"y":channel},contrasts={"Q":dict(spec,**options)})
    return result["designs"]["spot"]["scenarios"]["nominal"]
r = read()
print(r["contrasts"])
assert r["status"]=="pass"
for j,bounds in enumerate(r["contrasts"]["Q"]["current_ranges_A"]):
    # x and y individual currents overlap. Differential has a strict sign.
    x,y = [r["channels"][k]["current_ranges_A"][j] for k in "xy"]
    assert x[1]>y[0]
    power = case["row"]["lines"][0]["selected_W"]
    delta = 3*(power["x"][j]-power["y"][j])
    assert math.isclose(bounds[0],.75*delta)
    assert math.isclose(bounds[1],delta/3)
assert read(window_A=[0,1e-25])["status"]=="fail"
assert read(tolerance_A=0)["status"]=="unresolved"
assert read(window_A=[-2e-26,0])["status"]=="unresolved"
channel.update(limit_A=7e-26,window_A=[0,7e-26])
assert read()["contrasts"]["Q"]["reason"]=="channel"
