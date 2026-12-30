"""Exact two-column minimum with either the readout or movement active."""
from fractions import Fraction
import numpy as np
from os_photonics.source_minimum import lower, minimize

# x0 >= 1/8, x0+x1=1. Objective x0-x1. Ignore objective band.
args = dict(matrix=[[1, 0], [1, -1]], bands=[[.125, .75], [99., 100.]], base=[.5, .5])
for limit, expected in ((.25, -.25), (1., -.75)):
    for inset in (0., .01):
        result = minimize(**args, limit=limit, inset=inset, reserve=inset)
        assert result["status"] == "bounded_below"
        assert Fraction(result["lower"]) == expected
        assert lower(**args, limit=limit, weights=result["weights"],
                     adjustment=result["adjustment"]) == expected
with np.testing.assert_raises(ValueError):
    lower(**args, limit=1., weights=[1., -2.], adjustment=[0., 0.])
with np.testing.assert_raises(ValueError):
    minimize(**args, limit=1., reserve=2.)

# Unit mass stays at one site but picks the second density freely.
from os_photonics.readout_sign import replay

single = dict(matrix=[[1., 1.], [1., -1.]], bands=[[1., 1.], [0., 0.]], base=[1.], limit=0.)
assert Fraction(minimize(**single, profiles=2)["lower"]) == -1
assert replay(problem=single, fractions=[0, 1], profiles=2, rows=0, reference=[1, 0],
              tails_K=[[0., 0.]], budget_K=0.) == (-1, 0)
# Two sites. At most 1/8 may move to site 2, which prefers profile 2.
two = dict(matrix=[[1.]*4, [0., 2., 1., -1.]], bands=[[1., 1.], [0., 0.]],
           base=[.5, .5], limit=.25)
assert Fraction(minimize(**two, profiles=2)["lower"]) == -.625
with np.testing.assert_raises(ValueError):
    replay(problem=two, fractions=[0, 0, 0, 1], profiles=2, rows=0, reference=[1, 0, 0, 0],
           tails_K=[[0.]*4], budget_K=0.)
