from fractions import Fraction as F
from os_photonics.paired_scale import project

sample = [(65, 65), (35, 35)]
case = dict(samples=[sample], reference=[(50, 50)]*2,
            gain=[.8, 1.2], reference_share=[.4, .6])
assert project(**case) == (F(13, 20),)*2
assert project(**dict(case, samples=[sample, [(60, 60), (35, 35)]])) is None
assert project(**dict(case, samples=[[(50, 50)]*2], gain=[F(4,5), F(6,5)])) == (F(5,11), F(5,9))

from os_photonics.paired_scale import average

pair = dict(case, samples=[sample, [(60, 60), (40, 40)]], reference_scale=[1, 1])
assert average(**pair) == (F(5, 8),)*2
assert average(**dict(pair, reference_scale=[2, 2])) is None

from os_photonics.paired_scale import common

color = dict(pair)
color.pop("reference_scale")
assert common(colors=[color, color], reference_scale=[1, 1], panels=2) == (F(5,4),)*2
double = dict(color, reference=[(100, 100)]*2)
assert common(colors=[color, double], reference_scale=[1, 2], panels=1)
assert common(colors=[color, double], reference_scale=[1, 2], panels=2) is None
