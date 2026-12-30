"""Two exact extremizers and feasibility checks."""
from fractions import Fraction as F
from os_photonics.ramp_extrema import extrema

case = dict(means=[0]*4, split="1/2", knot="1/4", density=[1, 0, 3])
r = extrema(**case)
# |4t-1| has a symmetric V on the left, and is affine on the right.
assert r["lower"]["value"] == -F(1, 8)
assert r["upper"]["value"] == F(1, 8)
for level in (-1, 1):
    x = extrema(**dict(case, means=[level]*4))
    assert x["lower"]["value"] == x["upper"]["value"] == level*F(5, 4)
assert extrema(**dict(case, knot=".5"))["upper"]["value"] == 0
try:
    extrema(**dict(case, means=[-1, 1, 0, 0]))
except ValueError:
    pass
else:
    raise AssertionError("infeasible moment pair")
