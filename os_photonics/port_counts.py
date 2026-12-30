"""On/off and unit calibration for one stable two-mode detection chain."""
import json
import math
import sys
from fractions import Fraction

from .analyzer_state import _nearest, _dot, _add, _ZERO
from .count_limits import _mean_interval
from .port_state import _form, _optimize


def _group(intervals, forms, cuts):
    # t = 1/gain, z = dark/gain. Intersect all lower and upper bounds
    # on z first. The remaining affine functions bound t from either side.
    lows, highs = [], []
    for (left, _), (a, u, e) in zip(intervals, forms):
        for (_, right), (b, v, f) in zip(intervals, forms):
            h = left-right
            slope = _add(u, v, -1)
            offset = a-b+e+f
            if h == 0:
                cuts.append((_add(_ZERO, slope, -1), offset))
            else:
                side = lows if h < 0 else highs
                side.append((offset/h, tuple(x/h for x in slope)))

    def separate(state):
        lo, a, u = max((c+_dot(v, state), c, v) for c, v in lows)
        hi, b, v = min((c+_dot(v, state), c, v) for c, v in highs)
        if lo > hi:
            return _add(u, v, -1), b-a
        return None
    return separate


def infer(*, source, kind, dark, full, signals, objective, alpha, stationary,
          equal_duration, linear_poisson, unsaturated, shared=True):
    """All counts in one fixed design with dark and unit-power exposures.

    shared=False relaxes the gain and dark separately per signal while
    reusing the same calibration intervals. Counts are never replicated.
    """
    flags = (stationary, equal_duration, linear_poisson, unsaturated)
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not all(flag is True for flag in flags) or type(shared) is not bool
            or not isinstance(signals, list) or not signals or not 1e-12 <= alpha < 1):
        raise ValueError("declare source, fixed stable linear counting conditions and family risk")
    counts = [dark, full]+[row["count"] for row in signals]
    if any(type(n) is not int or not 0 <= n <= 10**12 for n in counts):
        raise ValueError("expected raw integer counts through 10^12")
    threshold = math.log(2*len(counts)/alpha)
    means = [_mean_interval(n, threshold) for n in counts]
    report = dict(source=source, kind=kind, alpha=alpha, shared=shared, mean_intervals=means)
    if means[1][1] <= means[0][0]:
        return dict(report, status="incompatible")
    if means[1][0] <= means[0][1]:
        return dict(report, status="unresolved", reason="unit calibration does not separate from dark")
    intervals = [tuple(map(Fraction, row)) for row in means]
    forms = [(Fraction(i), _ZERO, Fraction(0)) for i in (0, 1)]+[_form(row) for row in signals]
    cuts = []
    groups = [range(len(counts))] if shared else [(0, 1, i) for i in range(2, len(counts))]
    tests = [_group([intervals[i] for i in group], [forms[i] for i in group], cuts)
             for group in groups]

    def feasible(extra):
        while True:
            state = _nearest(extra+cuts)
            if state is None:
                return None
            violations = [test(state) for test in tests]
            if not any(violations):
                return state
            cuts.extend(cut for cut in violations if cut is not None)

    return dict(report, **_optimize(feasible, objective, 48))


if __name__ == "__main__":
    print(json.dumps(infer(**json.load(sys.stdin)), allow_nan=False))
