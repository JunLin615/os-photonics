"""Phase-sensitive held loads on a spatial path, compared with scalar geometric series."""
import math
import numpy as np
from os_photonics import port_load, space_guide

def path(gain):
    return space_guide.solve(points_nm=[[0,0,0],[0,0,500],[500,0,500]], up=[0,1,0],
        wavelength_nm=1000, modes=["x","y"],
        segments=[dict(n_eff=[[1,-math.log(gain)/math.pi]]*2),dict(n_eff=[[1,0]]*2)])

device = path(.8)
row = device["samples"][0]
request = dict(report=device, source="synthetic", max_condition=20, phase="exp(-iwt)",
    power_unit="W", channels=row["channels"], reference_planes_nm=row["reference_planes_nm"],
    lines=[dict(frequency_Hz=row["frequency_Hz"], incident=[[1,0],[0,0],[0,0],[0,0]])],
    knots=[dict(temperature_K=t,load=path(w)) for t,w in [(280,.1),(320,.5)]],
    temperature_K=300, held=path(.4), refined=path(.42))
result = port_load.validate(**request)
assert result["status"]=="computed"
r = result["lines"][0]
def power(w):
    return (.8/(1-.8*w))**2
for k,x,y in (("interpolation",.3,.4),("refinement",.4,.42),("total",.3,.42)):
    assert abs(r[k]["operator_norm"] - abs(x-y)) < 1e-14
    assert abs(r[k]["channel_delta_W"][2] - (power(x)-power(y))) < 1e-14
    print(k,r[k]["channel_delta_W"][2])
request["refined"]["samples"].clear()
assert port_load.validate(**request)["lines"][0]["states"]["refined"]=="missing_load"
with np.testing.assert_raises(ValueError):
    port_load.validate(**dict(request,temperature_K=280))
