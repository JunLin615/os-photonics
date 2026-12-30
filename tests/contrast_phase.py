"""Extrema and off-node tests for a shared contrast and coherent phase."""
import numpy as np
from os_photonics.contrast_phase import bounds, evaluate


def sample(t, phi):
    return abs((t-.31)**2+.8*np.exp(1j*(phi-.21)))**2


data = np.array([sample(t, np.arange(4)*np.pi/2) for t in np.linspace(0, 1, 5)])
np.testing.assert_allclose(evaluate(data, .73), sample(.73, np.arange(4)*np.pi/2), atol=1e-14)
# On this arc the cos term is positive. Both extremes can be found analytically.
exact = [sample(.31, -.5), sample(1, .21)]
prev = np.array([-np.inf, np.inf])
for depth in range(10):
    a = bounds(data, 0, .5, depth=depth)
    assert a["pieces"] == 1 << depth
    lo, hi = a["outer"]
    assert prev[0]-1e-14 <= lo <= exact[0]+1e-14 <= a["inner"][0]+2e-14
    assert prev[1]+1e-14 >= hi >= exact[1]-1e-14 >= a["inner"][1]-2e-14
    prev = a["outer"]
np.testing.assert_allclose(prev, exact, rtol=0, atol=2e-6)
pair = np.stack([data, -data], axis=-1)
result = bounds(pair, 0, .5, depth=2)
np.testing.assert_allclose(result["outer"][:, 0], -result["outer"][::-1, 1])
for invalid in (data[:-1], data[:, :-1], data*np.nan, data*1j):
    with np.testing.assert_raises(ValueError):
        bounds(invalid, 0, .2, depth=1)
with np.testing.assert_raises(ValueError):
    evaluate(data, 1.01)
