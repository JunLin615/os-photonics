"""Rational clipping on and beyond monitor boundaries."""
from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
from line_clusters import clusters
from line_extra import designs

a, b = clusters()
for k in range(5):
    assert sum(p*t**k for t, p in a.items()) == sum(p*t**k for t, p in b.items())
for name, response in designs():
    for point in (F(-1), F(0), F(1, 1000), F(1)):
        assert isinstance(response(point), F)
    x, y = [sum(p*response(t) for t, p in m.items()) for m in (a, b)]
    assert y-x == (F(1, 5) if name == "sign" else 0)
