"""Synthetic mesh differences survive transport and incoherent averaging."""
import json
from pathlib import Path
import subprocess
import sys
from os_photonics import patch_table as pt, solve

receive = dict(source="synthetic",irradiance_W_m2=1000,reference_sqrt_W=[1e-8,2e-9],phase_rad=[0,1])
collection = dict(na=1.3,analyzer=[0,1,0],receive=receive)
case = dict(task="array_patch",source="synthetic",pixel_nm=30,periods=[1,1],
            indices=[[[1.4,.04]]],irradiance_W_m2=1000,
            support=dict(n=1.5,feedback_rtol=1e-11,collections=[collection]))
axes = dict(gap_nm=[60],angle_deg=[10],azimuth_deg=[25],wavelength_nm=[520,560])
points = [dict(gap_nm=60,angle_deg=10,azimuth_deg=25,wavelength_nm=w) for w in (530,550)]
table = pt.reduce(case,axes,points,refined_subdivision=2)
groups = [dict(weight=w,rays=[dict(point=p,amplitudes_ps=[[1,0],[0,0]])])
          for w,p in zip([.4,.6],points)]
result = json.loads(subprocess.check_output([sys.executable,"-IS",str(Path(pt.__file__))],
    input=json.dumps(dict(operation="expose",table=table,groups=groups)).encode()))
r = result["channels"][0]
reference = 0.
for g,p in zip(groups,points):
    fixed = dict(case,subdivision=2,support=dict(case["support"],gap_nm=60),
                 jones=[[1,0],[0,0]],operation="finite",angle_deg=10,azimuth_deg=25,
                 wavelength_nm=p["wavelength_nm"])
    direct = solve(fixed)["result"]["finite"]["collections"][0]["receive"]
    reference += g["weight"]*direct["signal_W"]
assert abs(r["refined"]["signal_W"]-reference)<1e-27
for k in ("signal_delta_W","balanced_delta_W"):
    for v,w,z in zip(*[row[k] if isinstance(row[k],list) else [row[k]]
                       for row in (r["interpolation"],r["mesh"],r["combined"])]):
        assert abs(v+w-z)<1e-29
print(r)
table["validation"][0]["channels"][0]["refined"] = dict(status="unresolved")
missing = pt.expose(table,groups)["channels"][0]
assert missing["refined"]["missing_weight"] == .4
assert "mesh" not in missing and "interpolation" in missing
