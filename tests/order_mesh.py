"""Weak detector cubes in the analytic glass standing and transmitted waves."""
from pathlib import Path
from runpy import run_path
from copy import deepcopy
import math
import cmath
import json
from os_photonics import order_process

case = run_path(str(Path(__file__).with_name("order_disk.py")))
report = case["report"]
job = deepcopy(case["job"])
kappa = 1e-5
line = job["detector"]["lines"][0]
line["front"]["cells"][0]["n"] = [1,kappa]
line["rear"]["cells"][0]["n"] = [1.5,kappa]
job["mesh"] = dict(tolerance_W=1e-22,tolerance_A=1e-22,max_unknowns=47)
small = order_process.arrays(report,**job)
assert small["status"]=="unresolved"
assert small["estimate"]==dict(weyl_solves=144,linear_solves=16,worker_sessions=2,unknowns=48)
job["mesh"]["max_unknowns"] = 48
k = 2*math.pi/600
def watts(distance):
    phase = cmath.exp(1j*k*distance)
    base = k*1e9*kappa/376.730313*(40e-9)**3*4
    return base*abs(1/phase-.2*phase)**2,base*1.5*.8**2
p,t = [sum(xs)/2 for xs in zip(watts(60),watts(80))]
expected = .35*p-.4*t-1e-20
job["holdouts"][0].update(observed_A=expected,tolerance_A=1e-22,kind="analytic",source="weak-loss limit")
out = order_process.arrays(report,**job)
r = out["designs"]["glass"]["scenarios"]["nominal"]["readout"]
print(r["status"],r["mesh_change"]["full"],p,t)
assert out["accepted"]==["glass"]
for mesh,values in [(r,(p,t)),(r["original"],watts(70))]:
    for key,w in zip("RT",values):
        face = mesh["lines"][0]["optical"]["faces"][key]
        assert math.isclose(face["cell_absorbed_W"][0],w,rel_tol=1e-4)
        if mesh is r:
            assert len(face["octant_cell_absorbed_W"])==8
            assert math.isclose(sum(face["octant_cell_absorbed_W"]),face["cell_absorbed_W"][0])
sensor = job["detector"]
cal = dict(positive=sensor["positive"],negative=sensor["negative"],calibrations=[line["calibration"]])
csv = ("batch,design,scenario,reading,observed_A,tolerance_A,kind,source\n"
       f"lot,glass,nominal,difference_A,{expected},1e-22,analytic,weak loss\n")
def replay(saved):
    return order_process.replay(saved,batches=dict(lot=cal),holdouts_csv=csv,
                                required=job["required"])["results"]["lot"]
saved = json.loads(json.dumps(out,allow_nan=False))
lot = replay(saved)
assert lot["accepted"]==["glass"]
assert lot["designs"]["glass"]["scenarios"]["nominal"]["readout"]["mesh_change"]==r["mesh_change"]
saved["mesh"]["tolerance_W"]=0
assert replay(saved)["designs"]["glass"]["status"]=="unresolved"
