"""Separate spatial basis error from restrictions on influence coefficients."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd, lcm

from .patch_influence import _bounds, _dot, _problem


def _dependencies(rows):
    """Exact row relations, expressed in the original row order."""
    pivots, relations = {}, []
    for i, row in enumerate(rows):
        weights = [Q(i == j) for j in range(len(rows))]
        for j, (basis, label) in pivots.items():
            if row[j]:
                x = row[j]
                row = [v-x*u for v, u in zip(row, basis)]
                weights = [v-x*u for v, u in zip(weights, label)]
        if not any(row):
            relations.append(weights)
        else:
            j = next(k for k, x in enumerate(row) if x)
            pivots[j] = ([Q(v)/row[j] for v in row], [v/row[j] for v in weights])
    return relations


def _directions(relations):
    # In a d-dimensional relation space, intersect d-1 independent
    # coordinate hyperplanes to enumerate all orthant extreme rays.
    d = len(relations)
    columns = list(zip(*relations))
    for indices in combinations(range(len(columns)), d-1):
        constraints = [[columns[i][j] for i in indices] for j in range(d)]
        kernel = _dependencies(constraints)
        if len(kernel) == 1:
            yield [_dot(kernel[0], column) for column in columns]


def _integers(vector):
    scale = lcm(*(x.denominator for x in vector))
    values = [int(x*scale) for x in vector]
    divisor = gcd(*values)
    # Decimal strings preserve exact replay in clients with 53-bit integers.
    return [str(x//divisor) for x in values]


def patch_basis(*, sensitivity, observations, max_subsets):
    """Minimum common interval expansion with unrestricted nodal coefficients.

    Supply the same arguments as patch_influence. Only geometry, units
    and observation intervals constrain this diagnostic. max_subsets
    bounds the number of coordinate intersections after exact elimination.
    """
    if type(max_subsets) is not int or max_subsets < 0:
        raise ValueError("expected a nonnegative subset budget")
    rows, targets, _, _, missing = _problem(sensitivity, observations)
    report = dict(source=sensitivity["source"], unit=sensitivity["unit"],
                  observations=[v["source"] for v in observations])
    if any(missing):
        return dict(report, status="unresolved", missing_sensitivity_m2=missing)
    relations = _dependencies(rows)
    m, d = len(rows), len(relations)
    count = comb(m, d-1) if d else 0
    report.update(rank=m-d, subsets=count)
    if count > max_subsets:
        return dict(report, status="unresolved", reason="subset budget exceeded")
    best = Q(0)
    if d:
        for w in _directions(relations):
            low = sum(min(v*a, v*b) for v, (a, b) in zip(w, targets))
            high = sum(max(v*a, v*b) for v, (a, b) in zip(w, targets))
            distance = max(low, -high)/sum(map(abs, w))
            if distance > best:
                best = distance
                report["separator_integer_strings"] = _integers(w)
    return dict(report, status="incompatible" if best else "expressible",
                minimum_expansion=_bounds(best, best))
