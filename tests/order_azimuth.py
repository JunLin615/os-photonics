"""Three-axis Jones interpolation with a hidden azimuthal cutoff."""
from itertools import product
import json
import subprocess
import sys
from tempfile import NamedTemporaryFile
from os_photonics import order_bank, order_meter, order_pixels, order_spectrum as grid
from os_photonics.utilities import guide

job = guide("order_bank")["example"]
base = job["nodes"][0]
def node(w,a,z):
    return dict(base,wavelength_nm=w,angle_deg=a,azimuth_deg=z)

def solve(job,points):
    return order_bank.solve(**dict(job,nodes=[node(*p) for p in points]))

axes = ([600,610],[18,20],[30,32,34])
args = dict(knots_nm=axes[0],angles_deg=axes[1],azimuths_deg=axes[2],
            max_step_nm=10,max_step_deg=2,max_step_azimuth_deg=2,tolerance=.003)
bank = solve(job,list(product(*axes))+[(605,19,31),(605,19,32)])
table = grid.reduce_grid(bank,**args)
print(table["cells"])
assert table["cells"][1]["reasons"]==["untested"]
assert grid.read_grid(table,605,19,33)["status"]=="unresolved"
assert grid.read_grid(table,605,19,32)["status"]=="interpolated"
assert grid.read_grid(table,600,18,34)["status"]=="exact"
assert grid.read_grid(table,605,19,391)["status"]=="outside"
strict = grid.reduce_grid(bank,**dict(args,tolerance=0))
assert grid.read_grid(strict,605,19,31)["orders"]==[]
with NamedTemporaryFile("w") as f:
    json.dump(table,f)
    f.flush()
    result = json.loads(subprocess.check_output(
        [sys.executable,"-I","-S",grid.__file__,f.name,"607","19.3","30.4"]))
points = [(607,19.3,30.4),(607,18.4,31.7)]
fresh = solve(job,points)
actual = fresh["nodes"][0]["orders"]
change = order_bank._change(result["orders"],actual)
assert change<.003
for p,q in zip(result["orders"],actual):
    for key in ("direction","s_axis","p_axis"):
        assert max(abs(x-y) for x,y in zip(p[key],q[key]))<1e-14
lines = [dict(wavelength_nm=w,angle_deg=a,azimuth_deg=z,jones=[[.6,0],[0,.8]],power_W=.001)
         for w,a,z in points+[(607,19,33),(607,19,40)]]
inputs = dict(lines=lines,axis=[0,0,1],half_angle_deg=80)
meter = grid.receive_grid(table,**inputs)
direct = order_meter.read(fresh,**inputs)
print(change,meter["collected_W"],direct["collected_W"])
assert abs(meter["collected_W"]-direct["collected_W"])<4e-6
assert meter["missing_W"]==meter["unresolved_W"]==.001
beams = [dict(angle_deg=a,azimuth_deg=z,ps_sqrt_W_m2=[[600,0],[0,800]]) for w,a,z in points]
pixel = dict(center_nm=[50,0,1000],size_nm=[500,435],u=[1,0,0],v=[0,1,0])
args_px = dict(side="T",wavelength_nm=607,beams=beams,pixels=[pixel])
value = order_pixels.read(table,**args_px)["pixels"][0]
exact = order_pixels.read(dict(table,knots=fresh["nodes"]),**args_px)["pixels"][0]
print(value,exact)
assert abs(value["signed_W"]-exact["signed_W"])<1e-9
# No (-1,0) at the corners or held point. At azimuth 0 it propagates.
job["geometry"]["period_nm"] = 455
axes = (axes[0],axes[1],[-30,30])
bank = solve(job,list(product(*axes))+[(605,19,26)])
assert all(len(r["orders"])==2 for r in bank["nodes"])
assert len(solve(job,[(601,19.8,0)])["nodes"][0]["orders"])>2
cut = grid.reduce_grid(bank,**dict(args,azimuths_deg=axes[2],max_step_azimuth_deg=60))
assert "order_change" in cut["cells"][0]["reasons"]
