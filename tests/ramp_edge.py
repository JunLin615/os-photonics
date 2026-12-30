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

from os_photonics.ramp_edge import calibrate, correct

# Gain two makes a balanced input read 1/3. At split 3/8 the
# triangular mean is -1/2 and the observed contrast is -1/5.
args = dict(gain=(1, 3), split=("1/4", "1/2"), balanced=["1/3"]*2, rising=["-1/5"]*2)
assert calibrate(**args) == dict(gain=(2, 2), split=(F(3, 8),)*2)
assert calibrate(**args, mismatch="1/16")["split"] == (F(5, 16), F(7, 16))
assert calibrate(**dict(args, balanced=[1, 1])) is None
assert calibrate(**dict(args, rising=[1, 1])) is None
assert correct(interval=(-1, 1), gain=(1, 3)) == (-1, 1)
assert bound(**q, split_range=(".5", ".5")) == (F(1, 2),)*2
assert bound(**dict(q, density=(1, 1, 1), intervals=[(1, 1)]*2+[(0, 0)]*2),
             split_range=(".41", ".46")) == (F(".41"), F(".46"))
