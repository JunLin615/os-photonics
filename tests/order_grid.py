"""Synthetic 2D grating, fresh multi-angle predictions and coverage."""
import json
import subprocess
import sys
from tempfile import NamedTemporaryFile
from os_photonics import order_bank, order_meter, order_spectrum as grid
from os_photonics.utilities import guide

job = guide("order_bank")["example"]
base = job["nodes"][0]
def node(w,a):
    return dict(base,wavelength_nm=w,angle_deg=a)

corners = [node(w,a) for w in (600,610) for a in (18,20,22)]
bank = order_bank.solve(**dict(job,nodes=corners+[node(605,19)]))
args = dict(knots_nm=[600,610],angles_deg=[18,20,22],max_step_nm=10,
            max_step_deg=2,tolerance=.002)
table = grid.reduce_grid(bank,**args)
print(table["cells"])
assert grid.read_grid(table,605,21)["status"]=="unresolved"
assert grid.read_grid(table,610,22)["status"]=="exact"
assert grid.read_grid(table,607,20)["status"]=="interpolated"
assert grid.read_grid(table,611,19)["status"]=="outside"
strict = grid.reduce_grid(bank,**dict(args,tolerance=0))
assert grid.read_grid(strict,606,19)["status"]=="unresolved"
with NamedTemporaryFile("w") as f:
    json.dump(table,f)
    f.flush()
    read = json.loads(subprocess.check_output(
        [sys.executable,"-I","-S",grid.__file__,f.name,"607","19.3"]))
fresh = order_bank.solve(**dict(job,nodes=[node(607,19.3),node(603,18.4)]))
actual = fresh["nodes"][0]["orders"]
change = order_bank._change(read["orders"],actual)
assert change<.002
for p,q in zip(read["orders"],actual):
    for key in ("direction","s_axis","p_axis"):
        assert max(abs(x-y) for x,y in zip(p[key],q[key]))<1e-14
lines = [dict(wavelength_nm=w,angle_deg=a,azimuth_deg=31,jones=[[.6,0],[0,.8]],power_W=.001)
         for w,a in [(607,19.3),(603,18.4),(607,21),(607,17)]]
lines.append(dict(lines[0],azimuth_deg=32))
inputs = dict(lines=lines,axis=[0,0,1],half_angle_deg=80)
meter = grid.receive_grid(table,**inputs)
direct = order_meter.read(fresh,**inputs)
print(change,meter["collected_W"],direct["collected_W"])
assert abs(meter["collected_W"]-direct["collected_W"])<4e-6
assert meter["missing_W"]==.002 and meter["unresolved_W"]==.001
assert meter["covered_W"]==.002
