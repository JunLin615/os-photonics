"""Whole-plane and quadrant flux, partition, open exit, coherent interference."""
import json
import numpy as np
from os_photonics import hybrid_facet as facet
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
big = dict(id="all",side="right",width_nm=[3200,1792],center_nm=[0,0],
           angle_rad=0,distance_nm=190)
unit = dict(big,id="quarter",width_nm=[1600,896],center_nm=[800,448])
small = dict(big,id="spot",width_nm=[360,250],center_nm=[80,-50],angle_rad=.47)
windows = [big,unit,small]
for side in (p["right"],dict(p["right"],n_core=1.44)):
    result = facet.solve(**dict(p,right=side),windows=windows)
    trial = json.loads(json.dumps(result["fine"]))
    a = [[.3,.2]]*len(trial["ports"])
    a[0] = [1,0]
    drive = facet.drive(trial,a)
    records = drive["windows_W"]
    print(result["status"],records)
    full = records["all"]
    guided = sum(abs(complex(*z))**2 for z,port in zip(drive["outgoing_sqrt_W"],trial["ports"])
                 if port["side"]=="right")
    np.testing.assert_allclose([full["guided"],full["residual"],full["interference"]],
                               [guided,drive["radiation_W"]["right"],0],atol=2e-11)
    for key,value in full.items():
        np.testing.assert_allclose(records["quarter"][key]*4,value,atol=2e-11)
    if guided:
        assert abs(records["spot"]["interference"])>1e-5
    else:
        assert records["spot"]["total"]==records["spot"]["residual"]

# Rotated halves reassemble for a shifted full-vector device.
angle = small["angle_rad"]
delta = 90*np.array([np.cos(angle),np.sin(angle)])
parts = [dict(small,id=str(sign),width_nm=[180,250],
              center_nm=list(map(float,small["center_nm"]+sign*delta))) for sign in (-1,1)]
offset = dict(p,polarization="both",terms=5,right=dict(p["right"],center_nm=[70,30]))
result = facet.solve(**offset,windows=[small,*parts])
assert result["status"]=="unstable_port_count"
trial = result["fine"]
v = facet.drive(trial,[[1,.2]]+[[.1,-.4]]*(len(trial["ports"])-1))["windows_W"]
for name,power in v["spot"].items():
    np.testing.assert_allclose(v["-1"][name]+v["1"][name],power,atol=1e-12)
print(v["spot"])
