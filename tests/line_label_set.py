"""Exact conditional permutation comparisons. #1110 comment 8236014084."""
from contextlib import contextmanager
from fractions import Fraction as F
from itertools import permutations
from math import prod
from flint import arb, ctx
from os_photonics.line_label_set import conditional_labels, assignment_range


@contextmanager
def working_precision(bits):
    # Python 3.9 wheels of python-flint 0.6 expose ctx.prec only.
    previous = ctx.prec
    try:
        ctx.prec = bits
        yield
    finally:
        ctx.prec = previous


def check(means, totals):
    n = len(means)
    out = conditional_labels(means, totals, ".001")
    rows = {p: prod(m**totals[j] for m, j in zip(means, p)) for p in permutations(range(n))}
    total = sum(rows.values())
    assert out["normalizer"].overlaps(arb(str(F(total, max(rows.values())))))
    for i, probabilities in enumerate(out["probabilities"]):
        for j, probability in enumerate(probabilities):
            mass = sum(w for p, w in rows.items() if p[i] == j)
            assert probability.overlaps(arb(str(F(mass, total))))
    excluded = sum(w for p, w in rows.items() if any(j not in out["possible"][i] for i, j in enumerate(p)))
    assert 1000*excluded <= total


with working_precision(224):
    for n in range(2, 7):
        means = [91+7*i for i in range(n)]
        totals = [90+7*i for i in range(n)]
        check(means, totals)
        check(means, [100]*n)
        totals[0], totals[-1] = totals[-1], totals[0]
        check(means, totals)
    check([100, 1, 30], [80, 1, 1])
    result = conditional_labels([91+7*i for i in range(10)], [90+7*i for i in range(10)], ".001")
    for row in result["probabilities"]+list(zip(*result["probabilities"])):
        assert sum(row).contains(1)
    try:
        conditional_labels([1, 1], [0, 0], ".001", max_states=3)
    except ValueError:
        pass
    else:
        raise AssertionError("ignored subset budget")


with working_precision(224):
    # The first record can carry either weight, but never both.
    hull = assignment_range([arb(0), arb(3)], [1, 2], [[0, 1], [0, 1]])
    assert hull.contains(1) and hull.contains(2) and hull > 0 and hull < 3
    try:
        assignment_range([arb(0), arb(3)], [1, 2], [[1], [1]])
    except ValueError:
        pass
    else:
        raise AssertionError("missing matching")
