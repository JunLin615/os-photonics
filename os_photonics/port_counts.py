"""On/off and unit calibration for one stable two-mode detection chain."""
import json
import math
import sys
from fractions import Fraction

from .analyzer_state import _nearest, _dot, _add, _ZERO
from .count_limits import _mean_interval
from .port_state import _form, _number, _optimize, _observation_cuts


def _group(intervals, forms, cuts, drift=None):
    # t = 1/gain, z = dark/gain. Intersect all lower and upper bounds
    # on z first. The remaining affine functions bound t from either side.
    lows, highs = [], []
    if drift is not None:
        forms = [(a, (*u, c), e) for (a, u, e), c in zip(forms, drift)]
    zero = (Fraction(0),)*len(forms[0][1])
    direct = []
    for (left, _), (a, u, e) in zip(intervals, forms):
        for (_, right), (b, v, f) in zip(intervals, forms):
            h = left-right
            slope = _add(u, v, -1)
            offset = a-b+e+f
            if h == 0:
                direct.append((_add(zero, slope, -1), offset))
            else:
                side = lows if h < 0 else highs
                side.append((offset/h, tuple(x/h for x in slope)))

    if drift is not None:
        # From u.state + c*xi <= b derive affine bounds on xi.
        # Keep only active pairs of gain bounds, avoiding a quartic
        # table. Each failed trial adds a constraint excluding that xi.
        lower = [(Fraction(-1), _ZERO)]
        upper = [(Fraction(1), _ZERO)]

        def constrain(axis, bound):
            u, c = axis[:3], axis[3]
            if not c:
                return u, bound
            side = lower if c < 0 else upper
            side.append((bound/c, tuple(-x/c for x in u)))
            return None

        for axis, bound in direct:
            cut = constrain(axis, bound)
            if cut is not None:
                cuts.append(cut)

        def correlated(state, record=None):
            while True:
                left, a, u = max((c+_dot(v, state), c, v) for c, v in lower)
                right, b, v = min((c+_dot(v, state), c, v) for c, v in upper)
                if left > right:
                    return _add(u, v, -1), b-a
                violation = separate((*state, (left+right)/2), record)
                if violation is None:
                    return None
                cut = constrain(*violation)
                if cut is not None:
                    return cut

    else:
        cuts.extend(direct)

    def separate(state, record=None):
        lo, a, u = max((c+_dot(v, state), c, v) for c, v in lows)
        hi, b, v = min((c+_dot(v, state), c, v) for c, v in highs)
        if lo > hi:
            return _add(u, v, -1), b-a
        if record is not None:
            # Reconstruct one admissible point in the eliminated variables.
            # With common calibration all rows share t and z. The dark and
            # unit rows guarantee t>0. Intersect z intervals before choosing
            # a feasible response error independently for each signal.
            t = (lo+hi)/2
            nominal = [c+_dot(v, state) for c, v, _ in forms]
            left = max(t*l-f-e for (l, _), f, (_, _, e) in zip(intervals, nominal, forms))
            right = min(t*h-f+e for (_, h), f, (_, _, e) in zip(intervals, nominal, forms))
            if left > right or t <= 0:
                raise ArithmeticError("inconsistent calibration witness")
            z = (left+right)/2
            means, errors = [], []
            for (l, h), f, (_, _, e) in zip(intervals, nominal, forms):
                value = min(h, max(l, (z+f)/t))
                error = value*t-z-f
                if abs(error) > e:
                    raise ArithmeticError("response allowance exceeded")
                means.append(float(value))
                errors.append(float(error))
            record.append(dict(gain=float(1/t), dark=float(z/t), means=means,
                               errors=errors, xi=None if drift is None else float(state[3])))
        return None
    return separate if drift is None else correlated


def infer(*, source, kind, dark, full, signals, objective, alpha, stationary,
          equal_duration, linear_poisson, unsaturated, shared=True, drift=None,
          observations=(), witness=False):
    """All counts in one fixed design with dark and unit-power exposures.

    shared=False relaxes the gain and dark separately per signal while
    reusing the same calibration intervals. Counts are never replicated.
    drift supplies a signed full-scale fraction per signal frame,
    multiplied by one unknown number in [-1, 1]. Calibration frames
    have zero drift. The source state and detector gain remain fixed.
    Additional observations use port_state.bounds intervals on that same
    optical state. Their uncertainty must be supplied independently.
    """
    if type(witness) is not bool:
        raise ValueError("witness must be boolean")
    flags = (stationary, equal_duration, linear_poisson, unsaturated)
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured")
            or not all(flag is True for flag in flags) or type(shared) is not bool
            or not isinstance(signals, list) or not signals or not 1e-12 <= alpha < 1):
        raise ValueError("declare source, fixed stable linear counting conditions and family risk")
    if drift is not None:
        if not shared or not isinstance(drift, list) or len(drift) != len(signals):
            raise ValueError("drift needs common calibration and one coefficient per signal")
        drift = [Fraction(0), Fraction(0)]+list(map(_number, drift))
    counts = [dark, full]+[row["count"] for row in signals]
    if any(type(n) is not int or not 0 <= n <= 10**12 for n in counts):
        raise ValueError("expected raw integer counts through 10^12")
    threshold = math.log(2*len(counts)/alpha)
    means = [_mean_interval(n, threshold) for n in counts]
    report = dict(source=source, kind=kind, alpha=alpha, shared=shared, mean_intervals=means)
    if drift is not None:
        report["drift"] = list(map(float, drift[2:]))
    if means[1][1] <= means[0][0]:
        return dict(report, status="incompatible")
    if means[1][0] <= means[0][1]:
        return dict(report, status="unresolved", reason="unit calibration does not separate from dark")
    intervals = [tuple(map(Fraction, row)) for row in means]
    forms = [(Fraction(i), _ZERO, Fraction(0)) for i in (0, 1)]+[_form(row) for row in signals]
    cuts = _observation_cuts(observations)
    groups = [range(len(counts))] if shared else [(0, 1, i) for i in range(2, len(counts))]
    tests = [_group([intervals[i] for i in group], [forms[i] for i in group], cuts, drift)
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

    def calibrations(state):
        result = []
        for test in tests:
            if test(state, result) is not None:
                raise ArithmeticError("lost feasible endpoint")
        return result

    return dict(report, **_optimize(feasible, objective, 48, calibrations if witness else None))


if __name__ == "__main__":
    print(json.dumps(infer(**json.load(sys.stdin)), allow_nan=False))
