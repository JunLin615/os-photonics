"""Compare exclusion mass with exact rational permutation laws."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from flint import ctx
from os_photonics.line_label_set import pair_orders

with ctx.workprec(224):
    for n in (3, 4):
        means = [1, 3, 30, 35][:n]
        counts = [10, 2, 31, 31][:n]
        kept = pair_orders(means, counts, ".001", relative_ppm=100000)
        assert kept and len(kept) < len(list(permutations(range(n))))
        for scale in product([9, 10, 11], repeat=n):
            weights = {p: prod((m*s)**counts[j] for m, s, j in zip(means, scale, p))
                       for p in permutations(range(n))}
            excluded = sum(v for p, v in weights.items() if p not in kept)
            assert F(excluded, sum(weights.values())) <= F(".001")
    assert len(pair_orders([1, 1], [1, 100], ".001")) == 2
