from fractions import Fraction as F
from os_photonics.paired_scale import project

sample = [(65, 65), (35, 35)]
case = dict(samples=[sample], reference=[(50, 50)]*2,
            gain=[.8, 1.2], reference_share=[.4, .6])
assert project(**case) == (F(13, 20),)*2
assert project(**dict(case, samples=[sample, [(60, 60), (35, 35)]])) is None
assert project(**dict(case, samples=[[(50, 50)]*2], gain=[F(4,5), F(6,5)])) == (F(5,11), F(5,9))
