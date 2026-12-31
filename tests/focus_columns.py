"""Local index and displacement checks against direct planar optical inputs."""
from pathlib import Path
import runpy
import itertools
import json
import numpy as np
from os_photonics.focus_feedback import run
from os_photonics.focus_loss import solve

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
for key in ("cells","pitch_nm","near_nm","receivers"):
    del a[key]
a["glass_pupil"].update(radial=16,azimuth=16)
a["receivers"] = [dict(side="front",na=.8,jones=a["jones"])]
data.update(local_columns=True,case=[a],line_laws=[[dict(dn_dK=.001),{}]])
xyz = [[x*1e-9,y*1e-9,z*1e-9] for z in (-140,0) for y in (-25,25) for x in (-75,0,75)]
tet = [[i,i+a,i+a+b,i+10] for i in (0,1) for a,b,c in itertools.permutations([1,3,6])]
solid = dict(kind="solid",frame="bench",nodes_m=xyz,tetrahedra=tet,
             materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(tet),
             fixed=[3*i+j for i in range(12) for j in range(3) if i<6 or j!=2])
data.update(mechanics=dict(solid=solid,tolerance_m=1e-18))
out = run(**data)
json.dumps(out,allow_nan=False)
assert out["status"]=="computed",out["status"]
first,last = out["history"][0],out["history"][-1]
dz = np.array(last["interface_dz_nm"])
assert np.ptp(dz[:,0])>1e-6 and max(abs(dz[:,-1]))<1e-15
assert abs(dz[1,0]-sum(out["mechanics"]["result"]["displacement_m"][i][2] for i in (7,10))*5e8)<1e-12
assert abs(sum(out["optical"][0]["window_absorbed_W"])-last["heat_W"])<1e-18
for i,case in enumerate(out["case"][0]):
    assert solve(**case)==out["optical"][0]["columns"][i]
    layers = case["support_layers"]
    assert abs(sum(r["thickness_nm"] for r in layers)-140-dz[i,0])<1e-12
    for j,r in enumerate(layers[:3]):
        assert abs(r["n"][0]-1.24-.001*(last["temperature_K"][6-3*j+i]-300))<1e-14
    x = (i-1)*50
    cold = solve(**dict(a,receivers=None,near_nm=[[x,0,z] for z in (-20,-65,-100,-125)]))
    expected = sum(d*r["density_W_m3"] for d,r in zip([40,50,20,30],cold["rows"]))*2.5e-24
    assert abs(expected-sum(first["line_heat_W"][0][i::3]))<1e-17
flat = run(**dict(data,mechanics=None))
assert flat["status"]=="computed"
delta = last["receiver_W"][0][0]-flat["history"][-1]["receiver_W"][0][0]
print(delta)
assert abs(delta)>1e-15
print(dz[:,0],last["heat_W"])
data["grid"].update(capacity_J_m3K=1e6)
steps = run(**data,times_s=[0,2e-9,5e-9],power_scale=[[1],[0]])
assert steps["status"]=="computed"
warm,cool = steps["intervals"]
assert cool["energy"]["input_J"]==0
assert warm["endpoint"]["interface_dz_nm"][1][0]>cool["endpoint"]["interface_dz_nm"][1][0]>0
