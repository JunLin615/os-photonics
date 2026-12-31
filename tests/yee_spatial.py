"""Shifted voxel transfer and conditional peak budget through heating and cooling."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.yee3d import train

data = runpy.run_path(str(Path(__file__).with_name("yee_train.py")))
args = data["extended"]
limit = dict(source="synthetic endpoint error",sample_error_K=.01,max_K=500)
# A 50 nm voxel feeds four 50 x 50 x 100 nm cells in 1:3:1:3 proportions.
dt = 80*.5*50e-9/299792458.
unit = 1e6/dt
budget = dict(source="hypothetical uniform-in-time density bounds",
              voxel_W_m3=[[16*unit],[8*unit]],grid_W_m3=[[unit]+[0]*7,[0]*7+[2*unit]])
for feedback in (False,True):
    job = dict(args,feedback=feedback,peak_limit=limit)
    nominal = train(**job)
    lo,hi = nominal["conditional_peak"]["range_K"]
    out = train(**dict(job,peak_limit=dict(limit,max_K=hi+1)),spatial_error=budget)
    assert out["conditional_peak"]["status"]=="unresolved"
    np.testing.assert_allclose(out["conditional_peak"]["range_K"],[lo-5,hi+5])
    for run,scale,error in zip(out["pulses"],(1,.5),(3,5)):
        row = run["spatial_error"]
        np.testing.assert_allclose(np.array(row["mapped_W_m3"])/unit,[scale,3*scale,scale,3*scale,0,0,0,0],atol=1e-13)
        np.testing.assert_allclose(row["cumulative_K"],error)
    print(feedback,out["spatial_error"])
with np.testing.assert_raises(ValueError):
    train(**job,spatial_error=dict(budget,voxel_W_m3=[[-1],[0]]))
