"""Constrained expansion, two displaced dipoles and two receiver lines."""
import itertools
import json
from pathlib import Path
import runpy
from os_photonics.focus_feedback import run
from os_photonics.focus_loss import solve

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
for line in data["case"]:
    line["glass_pupil"].update(radial=40,azimuth=32)
    line.update(cells=[dict(center_nm=[x,0,35],n=[1.5,.1]) for x in (-35,35)])
for i,laws in enumerate(data["line_laws"]):
    data["line_laws"][i] = laws+[{}]
xyz = [[x*1e-9,y*1e-9,z*1e-9] for z in (0,60) for y in (-25,25) for x in (-75,0,75)]
tet = [[i,i+a,i+a+b,i+10] for i in (0,1) for a,b,c in itertools.permutations([1,3,6])]
solid = dict(kind="solid",frame="bench",nodes_m=xyz,tetrahedra=tet,
             materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(tet),
             fixed=[3*i+j for i in range(12) for j in range(3) if i<6 or j!=2])
data.update(mechanics=dict(solid=solid,tolerance_m=1e-18))
result = run(**data)
json.dumps(result,allow_nan=False)
assert result["status"]=="computed", result["status"]
history = result["history"]
motion = history[-1]["centers_nm"]
assert motion==[c["center_nm"] for c in result["case"][1]["cells"]]
assert history[0]["centers_nm"]==[[-35,0,35],[35,0,35]]
assert motion[0][2]>35 and motion[1][2]>35 and motion[0][2]!=motion[1][2]
for row in result["mechanics"]["trace"]:
    assert abs(sum(f for _,f in row["volume_fractions"])-1)<1e-10
for c,o in zip(result["case"],result["optical"]):
    assert solve(**c)==o
    fixed = dict(c,cells=[dict(site,center_nm=center) for site,center in zip(c["cells"],history[0]["centers_nm"])])
    diff = solve(**fixed)["receivers"][0]["total_W"]-o["receivers"][0]["total_W"]
    print(motion,diff)
    assert abs(diff)>1e-15

data["grid"]["capacity_J_m3K"] = 1e6
gates = run(**data,times_s=[0,2e-9,6e-9],power_scale=[[1,1],[0,0]])
assert gates["status"]=="computed"
warm,cool = gates["intervals"]
assert cool["receiver_J"]==[[0.],[0.]]
for a,b in zip(warm["endpoint"]["centers_nm"],cool["endpoint"]["centers_nm"]):
    print(a[2],b[2])
    assert a[2]>b[2]>35
