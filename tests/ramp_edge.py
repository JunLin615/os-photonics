from fractions import Fraction as F
from os_photonics.ramp_edge import bound, _extreme

assert _extreme(lambda x: x-2*x*x, F(0), F(1), 1) == F(1, 8)
q = dict(density=(1, 1, 1), knot="1/3", half_width=".1", intervals=[(1, 1)]*4)
assert bound(**q) == (1, 1)
assert bound(**q, shared=False) == (F(4, 5), F(6, 5))
# Constant response on a triangular source. The shifted split overestimates
# the source on one side by exactly the triangular remainder in magnitude.
q.update(density=(0, 1, 0), knot=".5")
assert bound(**q) == (F(12, 25), F(27, 50))
for change in (dict(half_width=".5"), dict(intervals=[(1, -1)]*4)):
    try:
        bound(**dict(q, **change))
    except ValueError:
        continue
    raise AssertionError("invalid input accepted")
