"""Compare all active chains with a rational grid containing every vertex."""
from fractions import Fraction as F
from itertools import product
from os_photonics.line_kernel_box import bias_vertices

points = [-1, 0, 1]
grid = [F(k, 8) for k in range(-2, 3)]
for step in (0, F(1, 8), F(1, 4), F(1, 2), 1):
    vertices = bias_vertices(points, ["-.25", ".25"], step)
    expected = set()
    for a, b, c in product(grid, repeat=3):
        if max(abs(a-b), abs(b-c)) > step:
            continue
        blocks = [[a]]
        for x, y in ((a, b), (b, c)):
            if abs(y-x) == step:
                blocks[-1].append(y)
            else:
                blocks.append([y])
        if all(any(abs(x) == F(1, 4) for x in block) for block in blocks):
            expected.add((a, b, c))
    assert set(vertices) == expected
