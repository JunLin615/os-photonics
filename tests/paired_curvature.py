"""Exact parabola, decreasing data, and a bound with a nonmonotone interpolant."""
from fractions import Fraction as Q
from os_photonics.paired_curvature import solve


def check(y, e=0, x=(.25, .5, .75)):
    return solve(kind="synthetic", source="three ordinates", budget_source="uniform",
                 rows=[dict(A=a, B=b, error_A=e, error_B=e) for a, b in zip(x, y)])


for y, c in [([.0625, .25, .5625], 1), ([.4375, .75, .9375], -1)]:
    out = check(y)
    assert out["status"] == "attained" and out["lower_exact"] == "2"
    assert Q(out["coefficients"][2]) == c
assert check([.25, .5, .75])["lower"] == 0
assert check([.5, .5, .5])["coefficients"] == ["1/2", "0", "0"]
assert check([.1, .11, .9])["status"] == "unresolved"
assert check([.1, .9, .8])["status"] == "excluded_monotone"
for x in ((.75, .5, .25), (.1, .1, .9)):
    try:
        check([.1, .2, .3], x=x)
    except ValueError:
        continue
    raise AssertionError(x)
