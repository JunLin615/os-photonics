"""Test whether a new loading follows from linear calibration alone."""
from fractions import Fraction as Q

from .patch_basis import _dependencies
from .patch_influence import _bounds, _problem


def patch_span(*, sensitivity, observations, forecast):
    """Give one exact prediction relation or an invisible coefficient shift.

    The result is conditional on consistent training data. Only spatial
    basis functions enter. No coefficient limits or priors are imposed.
    """
    if "interval" in forecast or not isinstance(observations, (list, tuple)) or not observations:
        raise ValueError("need training observations and an unlabeled forecast")
    rows, targets, _, _, gaps = _problem(sensitivity, [*observations, dict(forecast, interval=[0, 0])])
    report = dict(unit=sensitivity["unit"], source=sensitivity["source"],
                  training=[o["source"] for o in observations], forecast=forecast["source"])
    if any(gaps):
        return dict(report, status="unresolved", missing_sensitivity_m2=gaps)
    relations = _dependencies(rows)
    if relations and relations[-1][-1]:
        relation = relations[-1]
        weights = [-v/relation[-1] for v in relation[:-1]]
        low = sum(min(a*w, b*w) for w, (a, b) in zip(weights, targets))
        high = sum(max(a*w, b*w) for w, (a, b) in zip(weights, targets))
        return dict(report, status="spanned", outer=_bounds(low, high),
                    weights=[str(v) for v in weights])

    # Reduce the columns incrementally. At most m+1 independent columns
    # suffice to find an increment whose training outputs vanish and
    # whose forecast increment is exactly one in the output unit.
    basis = {}
    for index, column in enumerate(zip(*rows)):
        v = list(column)
        shift = {index: Q(1)}
        for pivot, (row, direction) in basis.items():
            x = v[pivot]
            if x:
                v = [a-x*b for a, b in zip(v, row)]
                for j, t in direction.items():
                    shift[j] = shift.get(j, 0)-x*t
        if not any(v):
            continue
        pivot = next(i for i, x in enumerate(v) if x)
        normalized = {j: t/v[pivot] for j, t in shift.items() if t}
        if pivot == len(observations):
            return dict(report, status="unspanned",
                        shift=[dict(node=j//4, component=("heat", "x", "y", "z")[j % 4],
                                    increment=str(t)) for j, t in sorted(normalized.items())])
        basis[pivot] = ([Q(x)/v[pivot] for x in v], normalized)
    raise ArithmeticError("inconsistent load rank")
