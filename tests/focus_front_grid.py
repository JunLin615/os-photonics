"""Front support and patterned membrane share a transient with finite backing."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.focus_membrane import thermal_grid
from os_photonics.focus_feedback import run

base = runpy.run_path(str(Path(__file__).with_name("focus_material_grid.py")))
data,args,material = (base[k] for k in ("data","args","material"))
grid = dict(base["grid"],shape=[3,1,20])
support = dict(pitch_nm=30,origin_nm=[-30,0,15],material_ids=[[[0,-1,1]]],
               line_indices=[[[1.45,.01],[1.6,.03]]])
film = dict(pitch_nm=30,origin_xy_nm=[-30,0],bottom_nm=[[30,0,30]],counts=[[[1,0,1]]],
            line_indices=[[[1.52,.08]]])
args.update(finite_support=support,membrane=film,support_names=["left","right"],
            membrane_names=["cap"],materials=dict(args["materials"],left=material(3,700),
            right=material(6,600),cap=material(2,1000)))
mesh = thermal_grid(grid,**args)
m = mesh["materials"]
assert m["left"]["nodes"]==[42,45,48] and m["right"]["nodes"]==[44,47,50]
assert m["cap"]["nodes"]==[51,53,54,56,57,59]
assert sorted(i for row in m.values() for i in row["nodes"])==list(range(60))
plain = thermal_grid(grid,**dict(args,voxel_backing=None))
assert plain["materials"]["film"]["nodes"]==list(range(33,42))
for change in (dict(membrane=dict(film,bottom_nm=[[0,0,30]])),
               dict(finite_support=dict(support,origin_nm=[-29,0,15])),dict(support_names=["left"])):
    try:
        thermal_grid(grid,**dict(args,**change))
    except ValueError:
        pass
    else:
        raise AssertionError(change)
out = run(**dict(data,grid=mesh,finite_support=support,membrane=film,line_laws=[[{}]*5]))
assert out["status"]=="computed",out["status"]
row, = out["intervals"]
rise = np.array(row["temperature_K"])-300
cp = np.full((20,3),500.)
cp[:11] = 800
cp[11:14,1] = 900
cp[14:17,0] = 700
cp[14:17,2] = 600
cp[17:,::2] = 1000
stored = np.sum(rise*(cp.ravel()+.5*rise))*1000*np.prod(grid["spacing_m"])
print(max(rise),stored,row["energy"])
np.testing.assert_allclose(stored,row["energy"]["stored_J"],atol=0,rtol=1e-8)
assert min(rise[m["cap"]["nodes"]])>0 and abs(row["energy"]["imbalance_J"])<1e-24
