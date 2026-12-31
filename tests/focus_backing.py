"""Resolve lateral variation and check the bench and mode origins against explicit cubes."""
from pathlib import Path
import json
import runpy

import numpy as np
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
del a["cells"],a["pitch_nm"]
a.update(near_nm=[[0,0,-70]],support_layers=[dict(n=[1.4,.09],thickness_nm=30),
                                             dict(n=[1.38,.05],thickness_nm=110)])
a["glass_pupil"].update(radial=112,azimuth=80)
a["receivers"].append(dict(a["receivers"][0],side="rear"))
support = dict(pitch_nm=30,origin_nm=[0,0,15],material_ids=[[[0]]],line_indices=[[[1.6,.08]]])
backing = dict(layers=1,pitch_nm=30,origin_xy_nm=[-30,0],shape_xy=[3,1])
law = dict(dn_dK=.003,heat_fraction=.6)
data.update(case=[a],line_laws=[[law,{},{}]],voxel_backing=backing,finite_support=support)
out = run(**data)
json.dumps(out,allow_nan=False)
print([out["optical"][0][k] for k in ("radial_change","azimuth_change","balance_error_W")])
assert out["status"]=="computed",out["status"]
last = out["history"][-1]
T = np.array(last["backing_temperature_K"])
field = np.array(last["temperature_K"]).reshape(5,3)
row = field[2]
np.testing.assert_allclose(T,[(2*row[0]+row[1])/3,row[1],(2*row[2]+row[1])/3],rtol=0,atol=1e-12)
assert np.ptp(T)>1e-4
assert abs(last["support_temperature_K"][0]-(field[2,1]+2*field[3,1])/3)<1e-12
print(T,last["receiver_W"],last["backing_absorbed_W"])
# Build the same optical and thermal geometry around a substrate origin.
del data["voxel_backing"],data["finite_support"]
data["grid"]["origin_m"][2] = -110e-9
a["support_layers"].pop(0)
a["near_nm"] = [[0,0,-40]]
a["receivers"][0]["modes"] = [dict(amplitude=[1,0],offset_nm=[0,0,30])]
a["pitch_nm"] = 30
a["cells"] = [dict(center_nm=[x,0,15],n=[1.4,.09]) for x in (-30,0,30)]
a["cells"].append(dict(center_nm=[0,0,45],n=[1.6,.08]))
manual = run(**dict(data,line_laws=[[{},law,law,law,{}]]))
assert manual["status"]=="computed"
ref = manual["history"][-1]
np.testing.assert_allclose(ref["line_heat_W"],last["line_heat_W"],rtol=1e-10)
np.testing.assert_allclose(manual["optical"][0]["cell_absorbed_W"][:3],last["backing_absorbed_W"][0])
for x,y in zip(out["optical"][0]["receivers"],manual["optical"][0]["receivers"]):
    np.testing.assert_allclose(x["total_sqrt_W"],y["total_sqrt_W"],rtol=1e-10)
