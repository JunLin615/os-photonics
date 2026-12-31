"""Independent two-frequency analyzer with shared and independent rotations."""
from math import pi
from pathlib import Path
import runpy
import numpy as np
from os_photonics.port_receiver import gates

data = runpy.run_path(str(Path(__file__).with_name("port_phase.py")))
job = data["job"]
del job["anchor_phase"]
def rotation(direction,axis):
    return dict(direction=direction,channels=["a","b"],axis=axis,slope=1)
mix = dict(source="synthetic",axes=[dict(range_rad=[-.3,.4],parts=2)],
           rotations=[rotation("incident",0),rotation("outgoing",0)])
job.update(anchor_mix=mix)
fixed = gates(**job)
nominal = data["nominal"]
np.testing.assert_allclose(fixed["mix_bounds_W"],nominal[:,None]*[1,1])
mix["axes"].append(dict(range_rad=[-.1,.2],parts=3))
mix["rotations"][1]["axis"] = 1
out = gates(**job)
print(out["mix_bounds_W"])
np.testing.assert_allclose(out["mix_bounds_W"],nominal[:,None]*[np.cos(.5)**2,1])
job["analyzer"] = [[.3,.2],[.7,-.1]]
job["lines"][1]["incident"] = [[0,1],[.5,.1]]
out = gates(**job)
def rot(theta):
    c,s = np.cos(theta),np.sin(theta)
    return np.array([[c,-s],[s,c]])
for x in np.linspace(-.3,.4,13):
    for y in np.linspace(-.1,.2,11):
        h = rot(y)@np.array([.3+.2j,.7-.1j])
        p,q = [.5*np.vdot(h,rot(x)@v) for v in ([1,1],[1j,.5+.1j])]
        for i,(lo,hi) in enumerate(out["mix_bounds_W"]):
            beat = np.exp(-2j*pi*(i+.5)/4)*np.sinc(.25)
            w = abs(p)**2+abs(q)**2+2*(q*p.conjugate()*beat).real
            assert lo-1e-14<=w<=hi+1e-14
