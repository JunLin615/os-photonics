"""Independent 1 nm subcell counting and enthalpy on a nonaligned bench."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.focus_membrane import thermal_grid
from os_photonics.focus_feedback import run

base = runpy.run_path(str(Path(__file__).with_name("focus_front_grid.py")))
args,data,film,support = (base[k] for k in ("args","data","film","support"))
grid = dict(base["grid"],origin_m=[-48e-9,-20e-9,-144e-9],
            shape=[3,1,13],spacing_m=[32e-9,40e-9,16e-9])
args["materials"]["cap"]["density_kg_m3"] = 1800
mesh = thermal_grid(grid,mix_cells=True,**args)
out = run(**dict(data,grid=mesh,finite_support=support,membrane=film,line_laws=[[{}]*5]))
assert out["status"]=="computed",out["status"]
row, = out["intervals"]
rise = np.array(row["temperature_K"]).reshape(13,1,3)-300
z,y,x = np.ogrid[-144:64,-20:20,-48:48]
z,y,x = z+.5,y+.5,x+.5
strip = (abs(y)<15)&(abs(x)>15)&(abs(x)<45)
cap = strip&(z>=30)
cp = np.select([(z>=-140)&(z<-30),(z>=-30)&(z<0)&(abs(x)<15)&(abs(y)<15),
                cap,strip&(z>=0)&(x<0),strip&(z>=0)],[800,900,1000,700,600],500)
cp = np.where(z>=60,500,cp)
rho = np.where(cap&(z<60),1800,1000)
delta = rise.repeat(16,0).repeat(40,1).repeat(32,2)
stored = np.sum(rho*delta*(cp+.5*delta))*1e-27
print(len(mesh["materials"]),stored,rise.max(),row["energy"])
np.testing.assert_allclose(stored,row["energy"]["stored_J"],rtol=1e-8,atol=0)
with np.testing.assert_raises_regex(ValueError,"overlap"):
    thermal_grid(grid,**dict(args,mix_cells=True,membrane=dict(film,bottom_nm=[[29,0,30]])))
