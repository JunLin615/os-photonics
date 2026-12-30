from math import tanh, pi
from os_photonics.top_moment import response

case = dict(points_m=[[0, 0, 1]], power_W=[2], length_m=1, conductivity_W_mK=2)
assert abs(response(**case, mode=(1, 0))-tanh(pi)/pi) < 1e-15
assert response(**case, mode=(0, 0)) == 1
case.update(points_m=[[.25, .25, .25]])
assert response(**case, mode=(0, 0), cells=2) == .25
for n in (1, 3, -2):
    try:
        response(**case, mode=(1, 0), cells=n)
    except ValueError:
        continue
    raise AssertionError
