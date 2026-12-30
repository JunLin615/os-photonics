"""Saturation, dark clipping and exact equality on calibration boundaries."""
from fractions import Fraction as F
from os_photonics.split_law import compare


def check(pair, s=0, e=0, d=0, dark=(0, 0)):
    result = compare(red_pair=pair, nominal_counts=100, split_error=s,
                     relative_error=e, dark_means=dark, dark_change=d)
    assert result["equal"] == (result["gap_counts"] == "0")
    assert all(abs(F(x)-F(y)) <= F(s) for x, y in zip(result["fractions"], pair))
    return F(result["gap_counts"])


for pair in ((0, 1), (1, 0)):
    assert check(pair) == 100
    assert check(pair, s=".5") == 0
    assert check(pair, d=50, dark=(50, 50)) == 0
    assert check(pair, d=50, dark=(0, 50)) == 50
    assert check(pair, e=".01") == 99
assert check((".4", ".6"), e=".2") == 0
assert check((".4", ".6"), e=".199") == F("0.1")
assert check((0, 0), e=".99") == 0
