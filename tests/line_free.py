"""Degenerate, impossible and many-center monitor targets."""
from fractions import Fraction as F
from os_photonics.line_free import broaden, witness
from os_photonics.line_uniform import transferred
from os_photonics.line_metamer import moments

for shape in ("uniform", "triangle"):
    for h in (0, F(1, 7), F(999, 1000), 1):
        for points in ({-1: 1}, {1: 1}, {F(1, 4): 1}, {-1: F(1, 3), 1: F(2, 3)},
                       {F(i, 7): F(1, 15) for i in range(-7, 8)}):
            target = broaden(points, h, shape)
            if shape == "uniform":
                assert target == transferred(moments(points), h)
            solution = witness(target, h, shape)
            assert len(solution) <= 3 and broaden(solution, h, shape) == target
    for v, w in ((-1, 0), (1, 1), (0, 1), (0, F(1, 10)), (2, 0)):
        assert witness([1, 0, v, w], 0, shape) is None
    assert witness([1, 0, 0, 0], 1, shape) is None
