import json
from os_photonics.cooling_exchange import request

case = dict(length_m=2,conductivity_W_mK=1,capacity_J_m3K=10,cells=2,
            points_m=[[1.5,.5,.5],[.5,1.5,1.5]],power_W=[2,3],
            receivers_m=[[[0,1]]*3,[[1,2]]*3],offsets_s=[0,2],
            history=[[0,2,3],[1,4,1]],ends_s=[1,3],bath_K=300.,scale=2)
out = json.loads(json.dumps(request(**case),allow_nan=False))
data = out["request"]
assert data["times_s"]==[0,2,3,4,5,7,9]
assert out["indices"]==[[4,5],[5,6]]
for frame,k in zip(data["extra_power_W"],[1,4,3,0,0,0]):
    assert frame==[0,4*k,0,0,0,0,6*k,0]
for bad in (dict(history=[[0,0,1]]),dict(cells=3),dict(ends_s=[-1])):
    try:
        request(**dict(case,**bad))
    except ValueError:
        continue
    raise AssertionError

from os_photonics.cooling_exchange import activate
import numpy as np

t = np.array([0.,1.,2.,5.])
for init in (-10,0,3):
    raw = 300+1e6*(2+(init-2)*np.exp(-t/3))
    r = activate(times_s=t,indicated_K=raw,start=1,initial_rise_K=4,
                 lag_s=3.,scale=1e6,baseline_K=300.,radius_K=[1.]*4)
    assert np.allclose(r["rise_K"],2+2*np.exp(-(t[1:]-1)/3),rtol=1e-14,atol=0)
    assert r["radius_K"][0]==0 and 1e-6<r["radius_K"][1]<2e-6
