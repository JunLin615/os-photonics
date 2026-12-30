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
