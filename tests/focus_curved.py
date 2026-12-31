"""Finite two-material arch, measured against direct synthetic voxel input."""
import json
from os_photonics import solve
from os_photonics.cubepolar import curved_focus, curved_power

pupil=dict(source="synthetic",power_W=.001,na=.84,origin_xy_nm=[5,0])
support=dict(glass_pupil=pupil,panels=4)
a,b=[1.37,.02],[1.55,.003]
faces=[[[z+20,z,z+20]] for z in (0,20,60)]
data=dict(source="synthetic",indices=[a,b],pixel_nm=20,reference_nm=120,support=support,
          wavelengths_nm=[532],faces_nm=faces)
packet=json.loads(json.dumps(curved_focus(**data),allow_nan=False))
assert packet["surface"]["max_snap_nm"]==0
jones=[[.6,0],[0,.8]]
exposures=[dict(wavelength_nm=532,ensemble=[[1,*jones]],weight=1)]
reading=curved_power(packet,exposures)
assert reading["status"]=="computed"
manual=dict(task="array_patch",operation="finite",source="synthetic",periods=[1,1],
            layers=[dict(indices=[r]) for r in ([1,a,1],[a,b,a],[b,b,b],[b,1,b])],
            wavelength_nm=532,pixel_nm=20,support=dict(support,polarization=jones,n=1,gap_nm=40))
direct=solve(manual)["result"]["finite"]
sums=[0,0]
for s in direct["sites"]:
    x,y,z=s["ijk"]
    sums[int(z!=abs(x-1))]+=s["absorption_W"]
assert max(abs(v-w) for v,w in zip(sums,reading["material_W"]))<1e-17
optical=dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[1,0,0],[0,1,0],[0,0,1]],
             device=reading["device"])
grid=dict(frame="bench",shape=[3,1,4],origin_m=[-30e-9,-10e-9,0],spacing_m=[20e-9]*3)
mapped=solve(dict(task="volumegrid",optical=optical,grid=grid))["result"]
assert abs(mapped["mapped_W"]-sum(sums))<1e-17
flat=curved_focus(**dict(data,faces_nm=[[[z]*3] for z in (0,20,60)]))
control=curved_power(flat,exposures)["material_W"]
assert abs(sum(sums)-sum(control))>1e-10
print(sums,control,mapped["mapped_W"])

from pathlib import Path
import subprocess
import sys
import tempfile

with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/"packet.json"
    path.write_bytes(subprocess.check_output([sys.executable,"-I","-m","os_photonics.cubepolar"],
                     input=json.dumps(dict(curved_focus=data)).encode()))
    reader=Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    replay=json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                      input=json.dumps(dict(exposures=exposures)),text=True))
    assert replay==reading
