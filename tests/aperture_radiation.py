"""Analytic small patch, subdivision invariance and two-sided power accounting."""
from math import isclose, pi
from os_photonics._radiation import hemisphere
from os_photonics.aperture_return import solve
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
patch = dict(case["plane"],dx_nm=.001,dy_nm=.001,n=1.4,field_unit_v_m=5,
             ex=[[[1,0]]],ey=[[[0,0]]])
# Integral of the x-polarized point pattern on the hemisphere is 4 pi/3.
expected = (4*pi/3)*(5e-24/(500e-9/1.4))**2*1.4/(2*376.730313)
assert isclose(hemisphere(patch,4,8),expected,rel_tol=1e-9)
patch.update(dx_nm=600,dy_nm=300)
split = dict(patch,dx_nm=200,dy_nm=150,ex=[[[1,0]]*3]*2,ey=[[[0,0]]*3]*2)
assert isclose(hemisphere(patch,16,32),hemisphere(split,16,32),rel_tol=1e-13)
for screen in case["screens"]:
    screen.update(r=[0,.6],t=[.8,0])
case["radiation"] = dict(polar=12,azimuth=32)
out = solve(**case)
budget = out["radiation"]
print(budget)
assert out["status"]=="converged"
assert abs(budget["accounting_residual_W"]) < 1e-14*budget["drive_W"]
assert all(abs(s["difference_W"]) < 1e-14*s["front_W"] for s in budget["sheets"])
assert budget["sheets"][0]["back_W"]>0
case["screens"][0].update(r=[0,0],t=[0,0])
dark = solve(**case)["radiation"]
assert dark["transmitted_W"]==dark["reflected_W"]==0
assert dark["screens_W"]==budget["sheets"][0]["front_W"]
