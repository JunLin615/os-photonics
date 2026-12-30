"""Two source fractions, x0 + x1 = 1, x0-x1 <= 0, detector x0 targeting 1."""
from fractions import Fraction
from os_photonics.readout_budget import bound, search

problem = dict(matrix=[[1., 0.], [1., -1.]], bands=[[1., 1.], [-1., 0.]], base=[1.], limit=0.)
args = dict(problem=problem, rows=0, profiles=2)
fit = search(**args, inset=0., reserve=0., guard=.125)
assert Fraction(fit["lower"]) == Fraction(1, 2)
assert bound(**args, weights=[2., -1.], adjustment=[0.]) == Fraction(1, 2)
assert fit["fractions"][0] == .4375
