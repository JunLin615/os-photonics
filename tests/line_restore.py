"""Lagrange reconstruction, a degenerate vertex and infeasibility."""
from fractions import Fraction as F
from os_photonics.line_metamer import moments
from os_photonics.line_uniform import restore, transferred

points = [F(-1), F("-.3"), F(0), F(".2"), F(1)]
target = transferred(moments({x: F(1, 5) for x in points}), ".01")
extreme = restore(points, target, ".01")
assert len(extreme) == 2
assert all(len(s) <= 4 and min(s.values()) > 0 and transferred(moments(s), ".01") == target for s in extreme)
assert restore(points, [1, 0, 0, 0], 0) == [{0: 1}]
assert restore(points, [1, 0, 0, 0], ".01") == []
