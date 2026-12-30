"""Hand-integrated linear standards and signed amplitude checks."""
from fractions import Fraction as F
from os_photonics.ramp_shape import ramps, infer

k = F(1, 3)
linear = ramps([0, 1], (k, k))
assert linear == [(F(v, 9),)*2 for v in (1, 2, 5, 7)]
zero = [(0, 0)]*4
for sign in (-1, 0, 1):
    args = dict(base=zero, change=linear, amplitude=(-2, 2), residual=0,
                left=[(sign*F(v, 9),)*2 for v in (1, 2)])
    row = infer(**args)
    assert row["amplitude"] == (sign, sign)
    assert row["right"] == [(sign*F(v, 9),)*2 for v in (5, 7)]
assert infer(**dict(args, change=zero)) is None
assert infer(**dict(args, residual="1/9"))["amplitude"] == (F(1, 2), F(3, 2))
assert ramps([0, 1], ("1/4", "3/4"))[0] == (F(1, 12), F(1, 4))
