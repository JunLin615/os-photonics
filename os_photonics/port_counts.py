"""On/off and unit calibration for one stable two-mode detection chain."""
import json
import math
import sys
from fractions import Fraction

from .analyzer_state import _dot, _add, _ZERO
from ._port_projection import plane, nearest, envelope
from .count_limits import _mean_interval
from .port_state import _form, _number, _optimize, _observation_cuts, _outward


def _group(intervals, forms, cuts, drift=None, lower_forms=None):
    # t = 1/gain, z = dark/gain. Intersect all lower and upper bounds
    # on z first. The remaining affine functions bound t from either side.
    lows, highs = [], []
    if drift is not None:
        forms = [(a, (*u, c), e) for (a, u, e), c in zip(forms, drift)]
        if lower_forms is not None:
            lower_forms = [(a, (*u, c), e) for (a, u, e), c in zip(lower_forms, drift)]
    zero = (Fraction(0),)*len(forms[0][1])
    direct = []
    for (left, _), (a, u, e) in zip(intervals, forms):
        for (_, right), (b, v, f) in zip(intervals, lower_forms or forms):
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

        drift_min = envelope(lower, 1)
        drift_max = envelope(upper, -1)

        def correlated(state, record=None):
            while True:
                left, a, u = drift_min(state)
                right, b, v = drift_max(state)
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

    gain_min = envelope(lows, 1)
    gain_max = envelope(highs, -1)

    def separate(state, record=None):
        lo, a, u = gain_min(state)
        hi, b, v = gain_max(state)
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


def _gain_box(forms, slopes, lo, hi):
    """Enclose each signal independently inside a common gain interval."""
    lower, upper = [], []
    for (a, u, error), c in zip(forms, slopes):
        left, right = sorted([1+c*lo, 1+c*hi])
        # For p=a+u.q >= 0 the extreme factors apply directly. Cover
        # negative predictions too, including roundoff in rank-one rows.
        # ||u||-a = (u.u-a²)/(||u||+a) when the denominator is positive.
        negative = (max(0, (_dot(u, u)-a*a)/a) if a > 0 else sum(map(abs, u))-a)
        allowance = error+(right-left)*negative
        for target, factor in ((lower, left), (upper, right)):
            target.append((factor*a, tuple(factor*v for v in u), allowance))
    return lower, upper


def _feasibility(tests, cuts):
    # Observations only append separating planes between objective trials.
    fixed = []

    def feasible(extra):
        trial = list(map(plane, extra))
        while True:
            fixed.extend(map(plane, cuts[len(fixed):]))
            state = nearest(trial+fixed)
            if state is None:
                return None
            violations = [test(state) for test in tests]
            if not any(violations):
                return state
            cuts.extend(cut for cut in violations if cut is not None)
    return feasible


def _samples(inner, objective, steps, outer):
    """Find real shared gain witnesses on a finite set of exact midpoints."""
    if not inner:
        return dict(status="unresolved", indices=[])
    a, u, error = _form(objective)

    def feasible(extra):
        for _, _, _, _, check in inner:
            state = check(extra)
            if state is not None:
                return state
        return None

    def witness(state):
        for i, eta, constraints, test, _ in inner:
            if any(_dot(v, state) > b for v, b in constraints):
                continue
            record = []
            if test(state, record) is None:
                # Retain an outward bound on the remaining distance to
                # the true optimum before rounding the witness for JSON.
                center = a+_dot(u, state)
                record[0].update(segment=i, eta=float(eta), nominal=float(center),
                                 low_gap=_outward(center-error-Fraction(outer[0]), 1),
                                 high_gap=_outward(Fraction(outer[1])-center-error, 1))
                return record
        raise ArithmeticError("no matching common gain")

    result = _optimize(feasible, objective, steps, witness)
    result.update(status="witnessed", indices=[row[0] for row in inner])
    result["gaps"] = [result[key]["calibrations"][0][name]
                      for key, name in (("lower", "low_gap"), ("upper", "high_gap"))]
    return result


def infer(*, source, kind, dark, full, signals, objective, alpha, stationary,
          equal_duration, linear_poisson, unsaturated, shared=True, drift=None,
          observations=(), witness=False, gain_slopes=None, segments=1, steps=48, midpoints=False):
    """All counts in one fixed design with dark and unit-power exposures.

    shared=False relaxes the gain and dark separately per signal while
    reusing the same calibration intervals. Counts are never replicated.
    drift supplies a signed full-scale fraction per signal frame,
    multiplied by one unknown number in [-1, 1]. Calibration frames
    have zero drift. The source state and detector gain remain fixed.
    Additional observations use port_state.bounds intervals on that same
    optical state. Their uncertainty must be supplied independently.
    """
    if type(steps) is not int or steps < 1 or type(segments) is not int or segments < 1:
        raise ValueError("positive integer bisection and partition counts required")
    if type(midpoints) is not bool or (midpoints and gain_slopes is None):
        raise ValueError("midpoints requires gain slopes and a boolean flag")
    if gain_slopes is None and segments != 1:
        raise ValueError("segments require gain_slopes")
    if gain_slopes is not None:
        if (not shared or witness or not isinstance(gain_slopes, list)
                or len(gain_slopes) != len(signals) or any(abs(_number(c)) >= 1 for c in gain_slopes)):
            raise ValueError("use common calibration, no witness, and one gain slope below unity per signal")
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
    if gain_slopes is not None:
        slopes = [Fraction(0)]*2+list(map(_number, gain_slopes))
        active, checks, inner = [], [], []
        for i in range(segments):
            lo = Fraction(2*i, segments)-1
            hi = Fraction(2*(i+1), segments)-1
            lower, upper = _gain_box(forms, slopes, lo, hi)
            planes = cuts.copy()
            check = _feasibility([_group(intervals, upper, planes, drift, lower)], planes)
            if check([]) is not None:
                checks.append(check)
                active.append(i)
                if midpoints:
                    eta = (hi+lo)/2
                    fixed, _ = _gain_box(forms, slopes, eta, eta)
                    constraints = cuts.copy()
                    test = _group(intervals, fixed, constraints, drift)
                    sample = _feasibility([test], constraints)
                    if sample([]) is not None:
                        inner.append((i, eta, constraints, test, sample))

        def union(extra):
            for check in checks:
                state = check(extra)
                if state is not None:
                    return state
            return None

        out = _optimize(union, objective, steps)
        if out["status"] == "bounded":
            out["status"] = "outer_bound"
        if midpoints and checks:
            out["midpoints"] = _samples(inner, objective, steps, out["interval"])
        return dict(report, **out, segments=segments, active=active, gain_slopes=gain_slopes)
    groups = [range(len(counts))] if shared else [(0, 1, i) for i in range(2, len(counts))]
    tests = [_group([intervals[i] for i in group], [forms[i] for i in group], cuts, drift)
             for group in groups]

    feasible = _feasibility(tests, cuts)

    def calibrations(state):
        result = []
        for test in tests:
            if test(state, result) is not None:
                raise ArithmeticError("lost feasible endpoint")
        return result

    return dict(report, **_optimize(feasible, objective, steps, calibrations if witness else None))


if __name__ == "__main__":
    print(json.dumps(infer(**json.load(sys.stdin)), allow_nan=False))
