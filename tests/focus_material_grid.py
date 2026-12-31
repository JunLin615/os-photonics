"""Register a finite backing and verify temperature-dependent stored energy independently."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.focus_membrane import thermal_grid
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
del a["cells"],a["pitch_nm"]
a.update(near_nm=[[0,0,-70]],support_layers=[dict(n=[1.4,.09],thickness_nm=30),
                                             dict(n=[1.38,.05],thickness_nm=110)])
a["glass_pupil"].update(radial=112,azimuth=80)
backing = dict(layers=1,pitch_nm=30,origin_xy_nm=[0,0],shape_xy=[1,1])
grid = dict(frame="bench",shape=[3,1,15],origin_m=[-45e-9,-15e-9,-140e-9],
            spacing_m=[30e-9,30e-9,10e-9],faces={"z-":dict(temperature_K=300)})

def material(k,cp):
    return dict(k_W_mK=dict(source="synthetic",csv_text=f"T_K,k_W_mK\n290,{k}\n400,{2*k}\n"),
                density_kg_m3=1000,cp_J_kgK=dict(source="synthetic",
                csv_text=f"T_K,cp_J_kgK\n290,{cp-10}\n400,{cp+100}\n"))
args = dict(voxel_backing=backing,support_layers=a["support_layers"],layer_names=["film","base"],
            materials=dict(film=material(4,900),base=material(10,800),fill=material(1,500)),background="fill")
mesh = thermal_grid(grid,**args)
assert mesh["materials"]["film"]["nodes"]==[34,37,40]
assert mesh["materials"]["base"]["nodes"]==list(range(33))
assert mesh["materials"]["fill"]["nodes"]==[33,35,36,38,39,41,42,43,44]
try:
    thermal_grid(dict(grid,origin_m=[-44e-9,-15e-9,-140e-9]),**args)
except ValueError:
    pass
else:
    raise AssertionError("misaligned thermal region accepted")

data.update(case=[a],line_laws=[[{},{}]],voxel_backing=backing,grid=mesh,
            times_s=[0,1e-10],power_scale=[[1]])
out = run(**data)
assert out["status"]=="computed",out["status"]
row, = out["intervals"]
rise = np.array(row["temperature_K"])-300
cp = np.full(len(rise),500.)
cp[:33] = 800
cp[[34,37,40]] = 900
stored = np.sum(rise*(cp+.5*rise))*1000*np.prod(grid["spacing_m"])
print(max(rise),stored,row["energy"])
np.testing.assert_allclose(stored,row["energy"]["stored_J"],atol=0,rtol=1e-8)
assert max(rise)>0 and abs(row["energy"]["imbalance_J"])<1e-24
