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
