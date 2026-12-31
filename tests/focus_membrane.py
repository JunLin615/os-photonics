"""Arch with a patterned second material over a lossy planar stack."""
from pathlib import Path
import runpy
import json
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
del a["cells"],a["pitch_nm"]
a["glass_pupil"].update(radial=40,azimuth=32)
indices = [[1.5,.1],[1.35,.03]]
membrane = dict(pitch_nm=30,origin_xy_nm=[-30,0],bottom_nm=[[30,43,30]],
                counts=[[[1,1,1]],[[1,0,1]]],line_indices=[indices])
laws = [{},{},dict(dn_dK=.001),dict(dn_dK=.002,heat_fraction=.4)]
data.update(case=[a],line_laws=[laws],membrane=membrane)
out = run(**data)
json.dumps(out,allow_nan=False)
assert out["status"]=="computed",out["status"]
last = out["history"][-1]
powers = last["membrane_absorbed_W"][0]
assert min(powers)>0
print(powers,last["heat_W"],last["receiver_W"])
support = sum(out["optical"][0]["absorbed_W"])-sum(last["layer_minus_window_W"][0])
assert abs(last["heat_W"]-support-powers[0]-.4*powers[1])<1e-17
# Independent cube order and material list.
del data["membrane"]
a.update(pitch_nm=30,cells=[dict(n=indices[j],center_nm=[x,0,z])
                            for x,z,j in [(0,58,0),(-30,45,0),(30,45,0),(-30,75,1),(30,75,1)]])
data["line_laws"] = [laws[:2]+[laws[2]]*3+[laws[3]]*2]
manual = run(**data)
assert manual["status"]=="computed"
ref = manual["history"][-1]
assert abs(ref["heat_W"]-last["heat_W"])<1e-17
assert abs(ref["receiver_W"][0][0]-last["receiver_W"][0][0])<1e-17
assert len({tuple(s["n"]) for s in out["case"][0]["cells"]})>2
# Small constrained displacements of all five sites during exposure.
import itertools
del a["cells"],a["pitch_nm"]
xyz = [[x*1e-9,y*1e-9,z*1e-9] for z in (20,100) for y in (-25,25) for x in (-75,0,75)]
tet = [[i,i+p,i+p+q,i+10] for i in (0,1) for p,q,r in itertools.permutations([1,3,6])]
solid = dict(kind="solid",frame="bench",nodes_m=xyz,tetrahedra=tet,
             materials=[dict(E_Pa=7e10,nu=.25,alpha_per_K=2e-5)],material_ids=[0]*len(tet),
             fixed=[3*i+j for i in range(12) for j in range(3) if i<6 or j!=2])
data["grid"]["capacity_J_m3K"] = 1e6
data.update(line_laws=[laws],membrane=membrane,mechanics=dict(solid=solid,tolerance_m=1e-18))
pulse = run(**data,times_s=[0,2e-9,5e-9],power_scale=[[1],[0]])
assert pulse["status"]=="computed",pulse["status"]
warm,cool = [r["endpoint"] for r in pulse["intervals"]]
assert cool["membrane_absorbed_W"]==[[0.,0.]]
for initial,hot,cold in zip(out["membrane_sites"],warm["centers_nm"],cool["centers_nm"]):
    assert hot[2]>cold[2]>initial["center_nm"][2]
print(warm["centers_nm"])
