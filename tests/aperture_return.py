"""Discrete geometric series and arbitrary oriented transparent limit."""
from cmath import exp
from math import tau
from os_photonics.aperture_path import solve as propagate
from os_photonics.aperture_return import solve
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
tilted = solve(**case)
assert tilted["status"] == "converged"
assert solve(**dict(case,max_sweeps=1))["status"] == "unresolved"
path = guide("aperture_camera")["example"]["modes"][0]["path"]
for s in case["screens"]:
    s.update(r=[0,0],t=[1,0])
path["plane"] = case["plane"]
path["steps"][-1]["frame"] = case["screens"][-1]["frame"]
assert solve(**case)["transmitted"]["plane"] == propagate(**path)["steps"][-1]["plane"]

# Single midpoint per screen. Compare the two propagation directions analytically.
for i,s in enumerate(case["screens"]):
    s.update(frame=dict(case["frame"], origin_nm=[0,0,1000*(i+1)]), shape=[1,1],
             dx_nm=200,dy_nm=200,subcells=1,r=[0,.6],t=[.8,0])
phase = tau*1000/500
g = 200**2*exp(1j*phase)*(1-1j*phase)/(tau*1000**2)
r,t = .6j,.8
out = solve(**case)
for name,scale in (("ex",2),("ey",2j)):
    transmitted = scale*g*t*g*t/(1-r*r*g*g)
    reflected = scale*g*r+transmitted*r*g
    assert abs(complex(*out["transmitted"]["plane"][name][0][0])-transmitted)<1e-12
    sign = -1 if name == "ey" else 1
    assert abs(sign*complex(*out["reflected"]["plane"][name][0][0])-reflected)<1e-12
