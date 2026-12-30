"""Extrema and off-node tests for a shared contrast and coherent phase."""
import numpy as np
from os_photonics.contrast_phase import bounds, evaluate, paired_bounds, endpoint_boxes, fit_extrema, fit_frames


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


# With two independent coordinates this real amplitude can cancel.
# A common coordinate fixes the amplitude at one.
s = np.linspace(0, 1, 5)
surface = (1+s[:, None]-s[None, :])**2
table = surface[..., None]*np.ones(4)
for depth in (0, 2, 4):
    paired = paired_bounds(table, 0, np.pi, depth=depth)
    assert paired["pieces"] == 4**depth
    for key in ("outer", "inner"):
        np.testing.assert_allclose(paired[key], [0, 4], atol=1e-14)
    fixed = bounds(table[np.arange(5), np.arange(5)], 0, np.pi, depth=depth)
    np.testing.assert_allclose(fixed["outer"], [1, 1], atol=1e-14)
# Separable positive product with nontrivial phase and multiple observables.
table = (1+s[:, None, None, None])**2*pair
for arr in (table, table.swapaxes(0, 1)):
    paired = paired_bounds(arr, 0, .5, depth=2)
    for key in ("inner", "outer"):
        np.testing.assert_allclose(paired[key], result[key]*[[1, 4], [4, 1]], atol=1e-14)

# With material = t this sinusoid has extrema t ± (1+t) on the full circle.
q = s[:, None]+(1+s[:, None])*np.array([1, 0, -1, 0])
for depth in (0, 1, 2, 5):
    boxes = endpoint_boxes(q, 0, np.pi, depth=depth)
    u, v = boxes["fractions"].T
    np.testing.assert_allclose(u, np.arange(2**depth)/2**depth)
    np.testing.assert_allclose(boxes["lower"][:, 0], -1, atol=1e-14)
    np.testing.assert_allclose(boxes["upper"][:, 1], 1+2*v, atol=1e-14)
    assert np.all(-1 <= boxes["upper"][:, 0]+1e-14)
    assert np.all(1+2*u >= boxes["lower"][:, 1]-1e-14)

# Two incompatible readings of a phase-independent line. The minimax
# point is .3 with error .2, balancing readings .1 and .5.
line = np.repeat(s[:, None], 4, axis=1)
args = (line, [[0, .5], [1, .2]], [[.1, .1], [.5, .5]], 1.)
out = fit_extrema(*args, tolerance=1e-7, max_splits=64)
assert out["resolved"] and out["lower"] <= .2 <= out["upper"]
assert abs(out["fraction"]-.3) < 1e-7
assert not fit_extrema(*args, tolerance=1e-7, max_splits=0)["resolved"]
with np.testing.assert_raises(ValueError):
    fit_extrema(*args[:-1], 0., tolerance=.01, max_splits=10)

# Samples of t + sin(phi). Opposed frames determine both t and sin(offset).
signal = line + [0., 1., 0., -1.]
fit = fit_frames(signal, [0, np.pi], [.46, .26], 1., offset_rad=[-.3, .3],
                 tolerance=1e-6, max_splits=256)
assert fit["resolved"] and fit["upper"] <= 1e-6
assert abs(fit["fraction"]-.36) < 1e-6 and abs(np.sin(fit["offset_rad"])-.1) < 1e-6
with np.testing.assert_raises(ValueError):
    fit_frames(signal, [0], [1], 1., offset_rad=[1, 0], tolerance=1., max_splits=0)

# The same unknown material fraction drives both channels.
# The difference eliminates it and forces a lower bound of 0.3.
common = np.stack([line, line], axis=2)
for use_pair in (False, True):
    result = fit_frames(common, [0], [[.2, .8]], [1., 1.], offset_rad=[-.2, .2],
                        tolerance=1e-12, max_splits=0, pair_support=use_pair)
    assert result["resolved"] == use_pair
    np.testing.assert_allclose(result["upper"], .3, atol=1e-14)
    np.testing.assert_allclose(result["lower"], .3 if use_pair else 0., atol=1e-14)
