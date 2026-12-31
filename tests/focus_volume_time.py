"""Three-dimensional optical clock with a one-cell analytic cooling limit."""
from pathlib import Path
import runpy
import json
import numpy as np
from os_photonics.focus_feedback import run

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
for c in data["case"]:
    c.pop("cells")
    c.pop("pitch_nm")
    c["glass_pupil"].update(radial=16)
grid = data["grid"]
grid.update(capacity_J_m3K=1e6)
data.update(line_laws=[[{},{}],[{},{}]],times_s=[0,1e-9,4e-9,8e-9],
            power_scale=[[1,0],[0,.5],[0,0]])
result = run(**data)
json.dumps(result,allow_nan=False)
assert result["status"]=="computed"
state = np.full(15,300.)
for i,row in enumerate(result["intervals"]):
    dt = np.diff(data["times_s"])[i]
    updated = np.array(row["temperature_K"])
    t = updated.reshape(5,3)-300
    u = np.pad(t,1,mode="edge")
    u[0,1:-1] = -t[0]
    flux = (4*t-u[2:,1:-1]-u[:-2,1:-1]-u[1:-1,2:]-u[1:-1,:-2])*5e-7
    injected = np.sum(row["endpoint"]["line_heat_W"],axis=0)
    assert np.max(abs(flux.ravel()+(updated-state)*1e6*(50e-9)**3/dt-injected))<1e-15
    assert abs(row["energy"]["imbalance_J"])<1e-23
    assert row["receiver_J"][1 if i==0 else 0]==[0]
    print(row["end_s"],max(updated),row["energy"]["stored_J"])
    state = updated
assert row["energy"]["stored_J"]<0 and row["energy"]["input_J"]==0
assert run(**dict(data,max_steps=1))["failed_interval"]==0
grid.update(shape=[1]*3,spacing_m=[150e-9,50e-9,200e-9])
dt = 2e-9
out = run(**dict(data,times_s=[0,dt],power_scale=[[0,0]],initial_K=[301]))
assert abs(out["intervals"][0]["temperature_K"][0]-300-1/(1+dt*20/(1e6*(200e-9)**2)))<1e-10

from tempfile import TemporaryDirectory
from os_photonics import archive
with TemporaryDirectory() as folder:
    path = Path(folder)/"gated.zip"
    grid.update(shape=[3,1,5],spacing_m=[50e-9]*3)
    archive.write(path,[dict(id="3d",request=dict(utility="focus_feedback",arguments=data))],
                  source="synthetic two-line exposure")
    assert archive.read(path,"3d")["result"]==result
    row, = archive.replay(path,atol=0,rtol=0)
    assert row["matches"] and row["ok"]
    print(row["compared_numbers"])
