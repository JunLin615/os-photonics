"""Bounds on quadratic observables for two partially coherent input ports."""
from fractions import Fraction
from math import inf, isfinite, nextafter

from .analyzer_state import _nearest, _dot


def coefficients(matrix):
    """Hermitian quadratic form as offset and three real coefficients.

    State coordinates for a normalized pure input (a,b) are
    |a|²−|b|², 2 Re(a* b), 2 Im(a* b). Mixed states fill the unit ball.
    """
    (a, b), (c, d) = matrix
    a, b, c, d = map(complex, (a, b, c, d))
    if (not all(isfinite(abs(v)) for v in (a, b, c, d))
            or a.imag or d.imag or b != c.conjugate()):
        raise ValueError("expected finite Hermitian matrix")
    return [a.real/2+d.real/2, a.real/2-d.real/2, b.real, -b.imag]


def _number(x):
    if isinstance(x, bool) or not isfinite(x):
        raise ValueError("expected finite real numbers")
    return Fraction(x)


def _form(row):
    a, x, y, z = map(_number, row["coefficients"])
    error = _number(row["error"])
    if error < 0:
        raise ValueError("negative operator allowance")
    return a, (x, y, z), error


def _outward(value, direction):
    x = float(value)
    if (Fraction(x)-value)*direction < 0:
        x = nextafter(x, inf*direction)
    if not isfinite(x):
        raise ArithmeticError("observable exceeds finite output range")
    return x


def bounds(*, observations, objective, steps=48):
    """Outer objective interval with independent absolute row allowances.

    Each form supplies coefficients and error in that form's units. Measured
    rows also supply a two-entry interval. The feasibility tests use exact
    rational arithmetic on the supplied numbers. No calibration is inferred.
    """
    if type(steps) is not int or steps < 1:
        raise ValueError("expected positive bisection count")
    cuts = _observation_cuts(observations)
    return _optimize(lambda extra: _nearest(cuts+extra), objective, steps)


def _observation_cuts(observations):
    """Calibrated intervals that share the same optical state."""
    cuts = []
    for row in observations:
        a, u, e = _form(row)
        low, high = map(_number, row["interval"])
        if low > high:
            raise ValueError("unordered observation interval")
        cuts.extend([(u, high+e-a), (tuple(-v for v in u), a+e-low)])
    return cuts


def _optimize(feasible, objective, steps, witness=None):
    a, u, e = _form(objective)
    initial = feasible([])
    if initial is None:
        return dict(status="incompatible")

    def extreme(sign):
        # Optimize sign times the linear part. Start with a feasible value
        # and an upper bound valid on the containing coordinate cube.
        normal = tuple(-sign*v for v in u)
        state = initial
        lo = -_dot(normal, state)
        hi = sum(map(abs, u))
        for _ in range(steps):
            mid = (lo+hi)/2
            trial = feasible([(normal, -mid)])
            if trial is None:
                hi = mid
            else:
                state = trial
                lo = -_dot(normal, state)
        endpoint = dict(bound=_outward(a+sign*(hi+e), sign),
                        gap=_outward(hi-lo, 1), state=list(map(float, state)))
        if witness is not None:
            endpoint["calibrations"] = witness(state)
        return endpoint

    low, high = extreme(-1), extreme(1)
    return dict(status="bounded", interval=[low["bound"], high["bound"]],
                lower=low, upper=high)
