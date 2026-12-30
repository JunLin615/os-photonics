"""Check sign convention, mismatch priority and force discrepancy accounting."""
from unittest.mock import patch
from os_photonics.slit_pair_force import compare


config = dict(study=dict(wavelength_nm=532),irradiance_W_m2=1000,counter=[0,1])
family = dict(alpha=.01,slit=dict(receiver=config))
direct = dict(alpha=.01,drive={},wavelength_nm=532,irradiance_W_m2=1000)
case = dict(family=family,direct=direct,matched=True,alpha=.02,force_error_N=0.)
monitor = dict(status="bounded",center=[1,0],radius=.01)
left = dict(monitors={"+i":monitor},slit=dict(receiver=dict(conditional_N=[-4.,-1.])))
right = dict(drive=dict(monitor,center=[0,1]),force=dict(conditional_N=[2.,3.]))
with patch("os_photonics.slit_pair_force.cycle",return_value=left), \
     patch("os_photonics.slit_pair_force.read",return_value=right):
    out = compare(**case)
    assert out["status"]=="excluded" and out["gap_N"]==3
    out = compare(**dict(case,force_error_N=3.))
    assert out["status"]=="unresolved" and out["conditional_N"]==[2.,2.]
    right["drive"]["center"] = [0,-1]
    out = compare(**case)
    assert out["status"]=="incompatible" and "gap_N" not in out
    assert compare(**dict(case,matched=False))["status"]=="unresolved"
try:
    compare(**dict(case,alpha=.019))
except ValueError:
    pass
else:
    raise AssertionError("insufficient total risk budget")

# Rational disk intersection with containment, tangency and random arcs.
from os_photonics.slit_pair_force import _lens
from random import Random
from cmath import exp
rng = Random(761308)
assert _lens(0j,.5,1+0j,.5)==dict(center=[.5,0.],radius=0.)
assert _lens(0j,.5,1.000001+0j,.5) is None
assert _lens(1j,.5,1j,.125)["radius"]==.125
retained = 0
for _ in range(100):
    a,b = [complex(rng.random(),rng.random()) for i in range(2)]
    r,s = [rng.random() for i in range(2)]
    out = _lens(a,r,b,s)
    if abs(a-b)>r+s:
        assert out is None
        continue
    c = complex(*out["center"])
    assert out["radius"]<=min(r,s)+1e-14
    for j in range(100):
        u = exp(2j*3.141592653589793*j/100)
        for z in (a+r*u,b+s*u):
            if abs(z-a)<=r+1e-15 and abs(z-b)<=s+1e-15:
                retained += 1
                assert abs(z-c)<=out["radius"]+1e-14
assert retained>1000
