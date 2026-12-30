"""Independent strip meeting, inconsistent standard, and raw reference counts."""
from fractions import Fraction as F
from os_photonics.ramp_dark import _gain_region, _vertices, solve
from os_photonics.utilities import guide

refs = [dict(plus_share=[.5, .5], gain_coefficient=s) for s in (F(1, 4), F(-1, 4))]
shares = [(F(5, 9), F(5, 9)), (F(3, 7), F(3, 7))]
region = _gain_region(F(1, 2), F(2), refs, shares)
assert list(_vertices(region, 0, 1)) == [(1, 1, 1)]
assert _gain_region(F(1), F(2), refs, [(0, F(1, 4))]*2) is None
case = guide("ramp_dark")["example"]
standard = dict(id="ref", plus_share=[.5, .5], gain_coefficient=0, ports=[1100000, 1000000],
                dark=dict(id="blocked", ports=[0, 0], duration_ratio=4))
assert solve(**case, references=[standard])["status"] == "outer"
assert solve(**case, references=[dict(standard, ports=[100000, 1000000])])["status"] == "reference_mismatch"
try:
    solve(**case, references=[standard, standard])
except ValueError:
    pass
else:
    raise AssertionError("reused reference ID")
