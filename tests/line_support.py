"""Exact chain support vs vertices and adjacent-pair bounds. #1110 comment 8235399763."""
from fractions import Fraction as F
from itertools import product
from os_photonics.line_kernel_box import bias_vertices
from os_photonics.line_support import maximize_bias

box = lo, hi = F("-.051"), F("-.049")


def check(points, weights, rate, target):
    value, path = maximize_bias(points, weights, box, rate)
    assert len(path) == len(points) and all(lo <= x <= hi for x in path)
    assert all(abs(b-a) <= rate*(v-u) for a, b, u, v in zip(path, path[1:], points, points[1:]))
    assert value == target == sum(w*b for w, b in zip(weights, path))


for rate in map(F, ["0", ".001", ".01", ".1"]):
    t = list(map(F, ["-1", "-.43", "0", ".06", ".7", "1"]))
    vertices = bias_vertices(t, box, rate)
    for costs in product((-1, 0, 1), repeat=6):
        target = max(sum(w*b for w, b in zip(costs, path)) for path in vertices)
        check(t, costs, rate, target)
    check([F(k, 128) for k in range(-128, 129)], [1, -1]*128+[1],
          rate, hi+128*min(rate/128, hi-lo))

assert maximize_bias([-1, 1], [1, -1], [lo, lo], 1) == (0, (lo, lo))
for t, c, r in [([], [], 1), ([0, 0], [1, 2], 1), ([1, 0], [0, 0], 1),
                ([0], [], 1), ([2], [0], 1), ([0], [1], -1)]:
    try:
        maximize_bias(t, c, box, r)
    except ValueError:
        continue
    raise AssertionError(t)
