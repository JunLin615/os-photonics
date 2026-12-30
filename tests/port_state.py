"""Conditioned Bloch ball, incompatible axes and complex sign convention."""
from math import sqrt
from os_photonics.port_state import coefficients, bounds

x = dict(coefficients=[0, 1, 0, 0], error=0, interval=[.6, .6])
y = dict(coefficients=[0, 0, 1, 0], error=0, interval=[.9, 1])
z = dict(coefficients=coefficients([[1, -1j], [1j, 1]]), error=.01)
assert z["coefficients"] == [1., 0., 0., 1.]
result = bounds(observations=[x], objective=z)
lo, hi = result["interval"]
assert lo <= .19 and hi >= 1.81 and hi-lo < 1.62+1e-12
assert bounds(observations=[x, y], objective=z)["status"] == "incompatible"
assert bounds(observations=[x, dict(y, error=.2)], objective=z)["status"] == "bounded"
a = dict(coefficients=[0, 1, 1, 1], error=0)
lo, hi = bounds(observations=[], objective=a)["interval"]
assert lo <= -sqrt(3) and hi >= sqrt(3) and hi-lo < 2*sqrt(3)+1e-12
assert bounds(observations=[], objective=dict(x, coefficients=[0]*4))["interval"] == [0, 0]
