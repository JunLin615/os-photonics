"""Attain both ideal count differences with admissible dark levels."""
from fractions import Fraction as F
from os_photonics.line_phase_direction import difference

for gain in (F(0), F(1, 10), F(9, 10)):
    for dark in (0, 2, 20):
        low, high = difference((3, 5), (7, 11), gain, dark)
        assert high == 5/(1-gain)-(7-min(dark, 7))/(1+gain)
        assert low == (3-min(dark, 3))/(1+gain)-11/(1-gain)
        for x in range(4):
            for y in range(8):
                if abs(x-y) <= dark:
                    assert low <= (4-x)/(1-gain)-(8-y)/(1+gain) <= high
