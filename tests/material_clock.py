from fractions import Fraction as F
from random import Random
from os_photonics.material_clock import project

unit = (1, 1)
wide = (.5, 2.)
params = dict(conductivity=wide, capacity=wide, power=wide, clock=wide,
              lifetime=unit, decay=unit)
item, = project(boxes=[[0, 0, 1, 1]], **params)
assert item["external"] == [0, 0, 1, 1] and item["clock"] == [1, 1]
assert not project(boxes=[[0, 0, 1, 1]], **dict(params, power=(3, 3), conductivity=unit))
assert not project(boxes=[[0, 0, 1, 1]], **dict(params, clock=(1.1, 1.2)))
rng = Random(612)
for _ in range(100):
    k, c, p, f, t = [F(rng.randrange(900, 1100), 1000) for _ in range(5)]
    u, s, m = f*k/c-1, k/c-1, p/k
    row, = project(boxes=[[u, u, m, m]], **dict(params, lifetime=(t, t), decay=(f/t, f/t)))
    a, b, x, y = row["external"]
    assert a <= s <= b and x <= m <= y and b-a < 1e-15
    assert row["clock"][0] <= f <= row["clock"][1]
