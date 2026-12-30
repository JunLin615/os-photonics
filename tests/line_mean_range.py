"""Rational interior and corner checks under independent calibration errors."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod
from flint import arb, ctx
from os_photonics.line_label_set import conditional_labels

with ctx.workprec(224):
    means = [3, 5, 4]
    counts = [8, 5, 2]
    result = conditional_labels(means, counts, ".001", relative_ppm=100000)
    for scale in product([F(9, 10), F(1), F(11, 10)], repeat=3):
        weights = {p: prod((m*s)**counts[j] for m, s, j in zip(means, scale, p))
                   for p in permutations(range(3))}
        for i, row in enumerate(result["probabilities"]):
            for j, bound in enumerate(row):
                exact = sum(v for p, v in weights.items() if p[i] == j)/sum(weights.values())
                assert bound.contains(arb(str(exact)))
