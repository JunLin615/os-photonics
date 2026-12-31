"""Synthetic node network, deformation, phase and nonconvergence checks."""
from copy import deepcopy
import json

import numpy as np

from os_photonics.focus_loss import solve, steady, deform
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(na=.85,radial=28,azimuth=16)
case.update(receivers=[dict(side="front",na=.85,jones=case["jones"])],
            cells=[dict(n=[1.6,.07],center_nm=[7,0,30])],pitch_nm=30)
ref = deepcopy(case)
cold = solve(**case)
nodes = [dict(bath_W_K=1e-4,heat_fraction=.8),{},{}]
network = dict(nodes=nodes,links=[[0,1,2e-5],[1,2,1e-6]],bath_K=295,
               tolerance_K=1e-8,source="synthetic thermal resistors")
linear = steady(case=case,**network)
assert linear["status"]=="computed" and len(linear["history"])==2
q = np.array(cold["absorbed_W"]+cold["cell_absorbed_W"])*[.8,1,1]
expected = np.cumsum([sum(q)/1e-4,sum(q[1:])/2e-5,q[2]/1e-6])
assert max(abs(np.array(linear["history"][-1]["temperature_K"])-295-expected))<1e-12

nodes[0].update(expansion_K_inv=1e-3,dn_dK=[1e-3,-.0005],dn_z_dK=.002)
nodes[2].update(motion_nm_K=[[0,.3,0],[0,0,0],[.2,0,.1]],dn_dK=.001)
out = steady(case=case,**network)
json.dumps(out,allow_nan=False)
assert case==ref and out["status"]=="computed"
last = out["history"][-1]
rise = np.array(last["temperature_K"])-295
hot = out["case"]
assert abs(hot["support_layers"][0]["thickness_nm"]-110*(1+.001*rise[0]))<1e-12
assert abs(hot["cells"][0]["center_nm"][2]-30-.2*rise[0]-.1*rise[2])<1e-12
assert max(map(abs,last["imbalance_W"]))<1e-12
assert abs(sum(out["bath_out_W"])-sum(last["heat_W"]))<1e-12
z = lambda row: complex(*row["receiver_sqrt_W"][0])
print(len(out["history"]),rise,z(out["history"][0]),z(last),last["residual_K"])
assert abs(z(last)-z(out["history"][0]))>1e-5
assert solve(**hot)==out["optical"]
partial = steady(case=case,max_steps=2,relaxation=1e-12,**network)
assert partial["status"]=="thermal_unresolved"
bad = steady(case=dict(case,tolerance=1e-20),**network)
assert bad["status"]=="quadrature_unresolved" and len(bad["history"])==1
try:
    steady(case=case,**dict(network,links=[]))
except ValueError as exc:
    assert "thermal path" in str(exc)
else:
    raise AssertionError("floating thermal node")
