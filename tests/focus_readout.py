"""Independent time samples of an offset oscillator during pulsed feedback."""
from pathlib import Path
import runpy
import json
import numpy as np
from os_photonics.focus_feedback import run
from os_photonics.focus_volume import detect

data = runpy.run_path(str(Path(__file__).with_name("focus_volume.py")))["data"]
a = data["case"][0]
del a["cells"],a["pitch_nm"]
a["glass_pupil"].update(radial=16)
data["grid"]["capacity_J_m3K"] = 1e6
read = dict(source="synthetic locked LO",line=0,receiver=0,local_sqrt_W=[.01,.02],
            detuning_Hz=2.5e8,gates_s=[[1e-9,7e-9],[6e-9,8e-9]])
data.update(case=[a],line_laws=[[dict(dn_dK=.001),{}]],times_s=[0,2e-9,6e-9,8e-9],
            power_scale=[[1],[.25],[0]],readouts=[read])
out = run(**data)
assert out["status"]=="computed"
replay = detect(json.loads(json.dumps(out,allow_nan=False)),**read)
assert replay==out["readouts"][0]
first,dark = replay["gates"]
assert dark["signal_J"]==dark["difference_J"]==0
plus,minus = 0.,0.
for i,r in enumerate(out["intervals"]):
    s = complex(*r["endpoint"]["receiver_sqrt_W"][0][0])
    begin,end = data["times_s"][i:i+2]
    assert abs(abs(s)**2*(end-begin)-r["receiver_J"][0][0])<1e-25
    lo,hi = max(1e-9,begin),min(7e-9,end)
    t = lo+(np.arange(20000)+.5)*(hi-lo)/20000
    ref = (.01+.02j)*np.exp(-2j*np.pi*2.5e8*t)
    plus += np.mean(abs(s+ref)**2)*(hi-lo)/2
    minus += np.mean(abs(s-ref)**2)*(hi-lo)/2
assert abs(first["plus_J"]-plus)<1e-20
assert abs(first["minus_J"]-minus)<1e-20
print(first)
locked = detect(out,**dict(read,detuning_Hz=0,gates_s=[[0,2e-9]]))
phase = detect(out,**dict(read,detuning_Hz=0,gates_s=[[0,2e-9]],local_sqrt_W=[.02,-.01]))
assert locked["gates"][0]["quadrature_J"]==phase["gates"][0]["difference_J"]
