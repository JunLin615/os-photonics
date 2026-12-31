"""A patterned support and a free membrane in one coupled scattering solve."""
from pathlib import Path
import json
import runpy
import numpy as np
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
del a["pitch_nm"],a["cells"]
a["glass_pupil"].update(radial=96,azimuth=48)
support = dict(pitch_nm=30,origin_nm=[-30,0,15],material_ids=[[[0,0,0]],[[1,-1,1]]],
               line_indices=[[[1.5,.1],[1.35,.03]]])
membrane = dict(pitch_nm=30,origin_xy_nm=[-30,0],bottom_nm=[[65,77,65]],
                counts=[[[1,1,1]]],line_indices=[[[1.45,.05]]])
laws = [{},{},{},dict(dn_dK=.003),dict(dn_dK=.002,heat_fraction=.5)]
data.update(case=[a],line_laws=[laws],membrane=membrane,finite_support=support)
out = run(**data)
assert out["status"]=="computed",out["status"]
json.dumps(out,allow_nan=False)
last = out["history"][-1]
T = np.array(last["support_temperature_K"])
assert np.ptp(T[:3])>1e-4
# Independently integrate the three 30 nm footprints over 50 nm grid cells.
field = np.array(last["temperature_K"]).reshape(5,3)
row = (field[2]+2*field[3])/3
expected = [(2*row[0]+row[1])/3,row[1],(2*row[2]+row[1])/3]
np.testing.assert_allclose(T[:3],expected,rtol=0,atol=1e-12)
for site,t in zip(out["case"][0]["cells"][3:6],T):
    assert abs(site["n"][0]-1.5-.003*(t-300))<1e-13
power = last["support_absorbed_W"][0]
film = last["membrane_absorbed_W"][0][0]
back = sum(out["optical"][0]["absorbed_W"])-sum(last["layer_minus_window_W"][0])
assert abs(last["heat_W"]-back-film-sum(power[:3])-.5*sum(power[3:]))<1e-17
print(T,power,film,last["receiver_W"])
# Compare the illuminated membrane when the optically active base is removed.
bare = run(**{k:v for k,v in dict(data,line_laws=[laws[:3]]).items() if k!="finite_support"})
assert bare["status"]=="computed"
print(bare["history"][-1]["membrane_absorbed_W"])
assert abs(bare["history"][-1]["membrane_absorbed_W"][0][0]-film)>1e-10
# Rebuild the final problem manually with the support first in reverse layout.
from os_photonics.focus_loss import solve
sites = [(30,45),(-30,45),(30,15),(0,15),(-30,15)]
cells = [dict(center_nm=[x,0,z],n=[n+s*(t-300),k])
         for (x,z),t in zip(sites,reversed(T))
         for n,k,s in [(1.35,.03,.002) if z==45 else (1.5,.1,.003)]]
cells.extend(dict(center_nm=[x,0,z],n=[1.45,.05]) for x,z in [(-30,80),(0,92),(30,80)])
check = solve(**dict(a,pitch_nm=30,cells=cells))
assert check["status"]=="computed"
np.testing.assert_allclose(check["cell_absorbed_W"][:5],power[::-1],rtol=1e-11)
assert abs(check["receivers"][0]["total_W"]-last["receiver_W"][0][0])<1e-16
