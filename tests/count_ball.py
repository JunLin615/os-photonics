from fractions import Fraction as F
from os_photonics.count_ball import interval

for n in (0, 1, 10**12):
    a, b = [interval(n, risk=F(1, 2400), bits=bits) for bits in (96, 160)]
    assert a == b
    lo, hi = a["bounds"]
    assert 0 <= lo <= a["proposed"][0] <= n < a["proposed"][1] <= hi
    if not n:
        assert lo == 0 and F("8.476") < hi <= 9
