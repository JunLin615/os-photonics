"""Exact centered splitter fractions."""
from fractions import Fraction as F
from os_photonics.line_free import triangle_red

for r in ("1", ".01", "3"):
    assert triangle_red({0: 1}, ".2", r) == F(1, 2)
    assert triangle_red({1: 1}, 1, r) == F(1, 2)
    assert triangle_red({1: 1}, ".2", r)+triangle_red({-1: 1}, ".2", r) == 1
assert triangle_red({1: 1}, ".2", ".2") == 1
assert triangle_red({1: 1}, ".2", 1) == F(9, 10)
assert triangle_red({"1": "1/4", "-1": "3/4"}, ".2", ".2") == F(1, 4)
for h, r in ((0, 1), (1, 0), (2, 1)):
    try:
        triangle_red({0: 1}, h, r)
    except ValueError:
        continue
    raise AssertionError("invalid width accepted")
