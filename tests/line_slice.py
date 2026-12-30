"""Strict thresholds and degenerate monitor projections."""
from fractions import Fraction as F
from os_photonics.line_slice import opposite

# Only a zero-margin reading is common at the touching endpoint.
assert opposite(readings=[0, 1], bounds=[(1, 1), (-1, -1)], floor=0) is None
assert opposite(readings=[0, 0], bounds=[(1, 1), (-1, -1)], floor=1) is None
for middle in (0, F(1, 3), 1):
    x = [0, middle, 1]
    b = [(1, 2), (-3, -2), (2, 3)]
    r = opposite(readings=x, bounds=b, floor=".99")
    for j, key in enumerate(("positive", "negative")):
        weights = r[key]
        assert sum(weights.values()) == 1 and min(weights.values()) > 0
        assert sum(x[i]*p for i, p in weights.items()) == r["reading"]
        assert (-1)**j*sum(b[i][j]*p for i, p in weights.items()) > F(".99")
for bad in [dict(floor=-1), dict(readings=[]), dict(bounds=[(1, 0)])]:
    try:
        opposite(**{"readings": [1], "bounds": [(1, 1)], "floor": 0, **bad})
    except ValueError:
        continue
    raise AssertionError(bad)
