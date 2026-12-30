from os_photonics.ramp_partition import integrate
from os_photonics.ramp_extrema import extrema

args = dict(edges=[0, ".5", 1], means=[[0, 0], [0, 0]], knots=[0, ".25", 1], density=[1, 0, 3])
expected = extrema(means=[0]*4, split=".5", knot=".25", density=[1, 0, 3])
for key in expected:
    assert integrate(**args)[key]["value"] == expected[key]["value"]
v = integrate(**dict(args, knots=[0, ".25", ".75", 1], density=[1, 0, 1, 0]))
assert v["lower"]["value"] < 0 < v["upper"]["value"]
try:
    integrate(**dict(args, knots=[0, ".25", ".375", 1], density=[1, 0, 1, 0]))
except ValueError:
    pass
else:
    raise AssertionError("two interior source knots")
