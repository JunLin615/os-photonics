"""Synthetic two-material supported patch. Off-grid solves and detached reader."""
import json
import subprocess
import sys
from pathlib import Path

from os_photonics import solve, patch_table as pt

receive = dict(source="synthetic", irradiance_W_m2=1000,
               reference_sqrt_W=[1e-8,2e-9], phase_rad=[0,1])
lower = dict(na=1.3, analyzer=[0,1,0], receive=receive)
upper = dict(side="upper", na=.8, analyzer=[1,0,0], receive=receive)
case = dict(task="array_patch", source="synthetic", pixel_nm=30, periods=[1,1],
            indices=[[[1.4,.04],[1.6,.02]]], irradiance_W_m2=1000,
            support=dict(n=1.5,feedback_rtol=1e-11, collections=[lower,upper]))
axes = dict(gap_nm=[50,70], angle_deg=[10,20], azimuth_deg=[20,30], wavelength_nm=[520,560])
p = dict(gap_nm=60, angle_deg=14, azimuth_deg=25, wavelength_nm=532)
held = [p, dict(p,angle_deg=17)]
def run(cmd, **job):
    return json.loads(subprocess.check_output([sys.executable,"-I",*cmd],
                      input=json.dumps(job,allow_nan=False),text=True))
table = run(["-m","os_photonics.patch_table"],operation="reduce",request=case,axes=axes,held=held)
assert len(table["nodes"]) == 16
assert len(table["validation"][0]["corners"]) == 16
rays = [dict(point=h, amplitudes_ps=[[.6,0],[0,.8]]) for h in held]
result = run(["-S",str(Path(pt.__file__))],operation="receive",table=table,rays=rays)
actual = []
for ray in rays:
    args = dict(ray["point"])
    settings = dict(case["support"],gap_nm=args.pop("gap_nm"))
    direct = solve(dict(case,**args,support=settings,jones=ray["amplitudes_ps"],
                        operation="finite"))["result"]["finite"]["collections"]
    actual.append([complex(*v["receive"]["signal_sqrt_W"]) for v in direct])
for i, channel in enumerate(result["channels"]):
    z = sum(a[i] for a in actual)
    discrepancy = abs(complex(*channel["held"]["signal_sqrt_W"])-z)
    if discrepancy >= 1e-22:
        print("advisory #1990", i, discrepancy, "sqrt(W) >= 1e-22")
    assert abs(channel["held"]["balanced_W"][0]-2*(z.conjugate()*complex(1e-8,2e-9)).real)<1e-29
    assert abs(channel["prediction"]["signal_W"]-abs(z)**2-channel["signal_delta_W"])<1e-29
    print(i,table["validation"][0]["channels"][i]["operator_error_sqrt_W"],
          channel["signal_delta_W"],channel["balanced_delta_W"])
assert pt.read(table,dict(p, gap_nm=45))["channels"][0]["status"] == "outside_domain"
table["nodes"][0][0] = dict(status="unresolved")
a,b = pt.receive(table,rays)["channels"]
assert a["prediction"]["missing_rays"] == [0,1] and b["prediction"]["status"] == "computed"
assert pt.read(table,dict(p,gap_nm=70))["channels"][0]["status"] == "computed"
try:
    pt.reduce(case,axes,[{k:v[0] for k,v in axes.items()}])
except ValueError:
    pass
else:
    raise AssertionError("training point leaked into validation")

# A multi-affine phasor and destructive interference, independently of the solver.
from itertools import product
def value(gap_nm, angle_deg, azimuth_deg, wavelength_nm):
    return complex(gap_nm*angle_deg, azimuth_deg*wavelength_nm)
for node, xyz in zip(table["nodes"],product(*axes.values())):
    v = value(*xyz)
    node[0] = dict(status="computed",mode=[[v.real,v.imag],[0,0]])
u = pt.read(table,p)["channels"][0]
assert abs(complex(*u["mode"][0])-value(**p)) < 1e-10
pair = [dict(point=p,amplitudes_ps=[[sign,0],[0,0]]) for sign in (-1,1)]
assert pt.receive(table,pair)["channels"][0]["prediction"]["signal_W"] == 0
