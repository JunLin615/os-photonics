"""Blank power is shared across pitches, coherent overlap need not be."""
from pathlib import Path
from runpy import run_path
import math
from os_photonics import order_process as op

case = run_path(str(Path(__file__).with_name("order_objectives.py")))
archive = case["archive"]
s = case["row"]["lines"][0]["selected_W"]["ordinary"]
blank = [dict(wavelength_nm=600,blank_W=[k*s[0]/2,k*2*s[0]]) for k in (1,2)]
channel = dict(case["channel"],window_A=[0,1e-25],tolerance_A=1e-24)
def read(spec):
    result = op.photocurrent(archive,channels=dict(ordinary=spec),background=dict(ordinary=blank),
                             source="synthetic blank",kind="synthetic")
    return result["designs"]["spot"]["scenarios"]["nominal"]["channels"]["ordinary"]
r = read(channel)
print(r)
assert r["status"]=="unresolved"
for pair,p in zip(r["current_ranges_A"],s):
    assert pair[0]==channel["dark_A"]
    assert math.isclose(pair[1],1e-27+1.5*(math.sqrt(p)+math.sqrt(2*s[0]))**2)
# With zero overlap, the entire blank cancels in the mesh test.
for item in blank:
    item["overlap"]=[[0,0],[0,0]]
r = read(dict(channel,tolerance_A=1e-27,window_A=[0,2e-25]))
assert math.isclose(r["mesh_change_max_A"],1.5*abs(s[0]-s[1]))
assert r["status"]=="pass"
# Fixed destructive interference at pitch one, quadrature at pitch two.
for k,item in enumerate(blank,1):
    item.update(blank_W=[k*s[0]]*2,overlap=[[-1,-1],[0,0]])
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
600,0,0,1e-27,0
600,1e-25,0,5.1e-26,0
"""
r = read(dict(standards_csv=csv,limit_A=3e-25,tolerance_A=1e-25,window_A=[0,2e-25]))
print(r)
assert r["status"]=="pass"
assert r["current_ranges_A"][0]==[1e-27]*2
assert math.isclose(r["current_ranges_A"][1][0],1e-27+1.5*sum(s))
