"""A detector requires at least 3/4 of the mass at the second site."""
from fractions import Fraction
from os_photonics.source_movement import lower, search

args = dict(matrix=[[0, 1, 0, .5]], bands=[[.75, 1]], base=[.5, .5], profiles=2)
for inset in (0., .01):
    fit = search(**args, inset=inset)
    assert Fraction(fit["lower"]) == .5
    assert lower(**args, weights=fit["weights"], adjustment=fit["adjustment"]) == .5
assert Fraction(search(**dict(args, base=[0., 1.]))["lower"]) == 0
