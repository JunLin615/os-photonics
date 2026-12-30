"""Polynomial moment controls on triangular power spectra."""
from os_photonics.pupil_moments import coefficients

model = dict(source="triangular unit test",offsets_nm=[0,1],scale_nm=1,
             mixture_axes=[[0,0,1],[0,0,-1]])
rows = [dict(order=i,component="V",interval=[-1,1]) for i in range(5)]
values = coefficients(**model,limits=rows)
for i,row in enumerate(values):
    left = 2/((i+1)*(i+2))
    right = 2/(i+2)
    for (a,b),v in zip(row,[left,-left,right,-right]):
        assert abs(a-v)<1e-15 and abs(b-v)<1e-15
for field,value in (("component","bad"),("order",True),("interval",[1,0])):
    try:
        coefficients(**model,limits=[dict(rows[1],**{field:value})])
    except ValueError:
        continue
    raise AssertionError(field)
print("Core moments verified")

import json
from subprocess import check_output
import sys
from os_photonics.pupil_moments import enclose

cmd = [sys.executable,"-I","-m"]
sample = check_output(cmd+["os_photonics","--python-example","pupil_moments"])
request = json.loads(sample)
report = enclose(**request)
assert report==json.loads(check_output(cmd+["os_photonics.pupil_moments"],input=sample))
assert report["status"]=="opposite"
request["limits"].append(dict(component="Q",order=3,interval=[0,0]))
unique = enclose(**request)
assert unique["vertices"]==1 and unique["width_W"]==0
two = dict(model,knot_fractions=[.3,.7],response_W=[1,0,1,0],limits=[dict(rows[0],interval=[0,0])])
assert enclose(**two)["residual_W"]==[.5,.5]
assert enclose(**dict(two,limits=[dict(rows[1],interval=[2,3])]))["status"]=="incompatible"
