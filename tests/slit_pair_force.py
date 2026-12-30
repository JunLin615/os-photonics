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
