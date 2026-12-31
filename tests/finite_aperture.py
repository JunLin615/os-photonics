from cmath import exp
from math import hypot, tau
from os_photonics.finite_aperture import solve
from os_photonics.utilities import guide
from os_photonics.study import record, replay

case = guide("finite_aperture")["example"]
study = record(dict(utility="finite_aperture", arguments=case), source="synthetic")
assert study["result"]["status"] == "propagated"
assert replay(study, atol=0, rtol=0)["matches"]
left, center, right = [complex(*v) for v in study["result"]["plane"]["field"][0]]
assert abs(left-right) < 1e-14 and abs(center) > abs(left)
radius, z, k = 1000, 1500, tau/500
r = hypot(radius, z)
exact = exp(1j*k*z)-z/r*exp(1j*k*r)
pitch = 10
grid = [[[int(i*i+j*j <= 100**2), 0] for i in range(-100, 101)] for j in range(-100, 101)]
disk = dict(case, plane=dict(case["plane"], field=grid, dx_nm=pitch, dy_nm=pitch),
            origin_nm=[-900, -800], target_origin_nm=[100, 200], shape=[1, 1], subcells=1)
actual = complex(*solve(**disk)["plane"]["field"][0][0])
assert abs(actual-exact) < .002, (actual, exact)
