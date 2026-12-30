"""Odd and even quartic-polynomial stencil check."""
import numpy as np
from os_photonics.symmetric_response import terms

for d in (-.25, 0., 2.):
    for h in (.125, .5):
        def pair(t):
            return [[1+x+7*x**3, 2-3*x*x+9*x**4] for x in (-t, t)]

        actual = terms(value=[1, 2], inner=pair(h), outer=pair(2*h), step=h, offset=d)
        np.testing.assert_allclose(actual, [[1, 2], [d, 0], [0, -3*d*d]], atol=1e-14)

case = dict(value=0, inner=[-1, 1], outer=[-2, 2], step=1, offset=2)
np.testing.assert_array_equal(terms(**case), [0, 2, 0])
for change in (dict(step=0), dict(value=np.inf), dict(outer=[0, 1j]), dict(inner=[])):
    with np.testing.assert_raises(ValueError):
        terms(**dict(case, **change))
