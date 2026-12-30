from decimal import localcontext, ROUND_UP
from fractions import Fraction as F
from os_photonics.count_decimal import interval

for n in (0, 1, 100, 10**12):
    result = interval(n, risk="1/2400")
    with localcontext() as ctx:
        ctx.prec = 7
        ctx.rounding = ROUND_UP
        assert interval(n, risk=F(1, 2400)) == result
    lo, hi = result["bounds"]
    assert 0 <= lo <= n < hi
    if not n:
        assert lo == 0 and F("8.476") < hi < F("8.477")
for n in (True, -1, 10**12+1):
    try:
        interval(n, risk="1/2400")
    except ValueError:
        continue
    raise AssertionError(n)
