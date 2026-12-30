from math import exp, isclose
from os_photonics.thermal_standard import scale, clock, intersect

assert scale(nominal_K=(2, 3), observed_K=(1.5, 4)) == (.5, 2.)
r = clock(early_K=(1, 1), late_K=(exp(-2),)*2, separation_s=4, lifetime_s=(2, 3))
assert isclose(r[0], 0., abs_tol=1e-15) and isclose(r[1], .5)
assert clock(early_K=(1, 2), late_K=(2, 3), separation_s=1, lifetime_s=(1, 1)) is None
boxes = [(-.1, 0., 1., 1.), (0., .2, 1., 2.)]
assert intersect(boxes=boxes, offset=(.1, .3), multiplier=(.5, 1.5)) == [(.1, .2, 1., 1.5)]
