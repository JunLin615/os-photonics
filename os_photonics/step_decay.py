"""Three equally spaced samples of an ideal first-order step response."""
from decimal import Decimal, localcontext
from fractions import Fraction
from math import isfinite


def _number(value):
    if type(value) not in (int, float, Decimal) or not isfinite(value):
        raise ValueError("expected finite numbers")
    return Fraction(str(value))


def _seconds(ratio, interval):
    if ratio == 0:
        return 0.
    if ratio == 1:
        return None  # unbounded above
    with localcontext() as ctx:
        ctx.prec = 40 + len(str(ratio.denominator))
        log_ratio = (Decimal(ratio.numerator) / ratio.denominator).ln()
        result = float(-Decimal(interval.numerator) / interval.denominator / log_ratio)
    if not 0 < result < float("inf"):
        raise ArithmeticError("unresolved lifetime scale")
    return result


def solve(*, readings_K, errors_K, interval_s, clock_radius=None):
    """Return limiting times in nominal seconds and optionally calibrated seconds."""
    y = list(map(_number, readings_K))
    e = list(map(_number, errors_K))
    step = _number(interval_s)
    clock = None if clock_radius is None else _number(clock_radius)
    if (len(y) != 3 or len(e) != 3 or min(e) < 0 or step <= 0
            or (clock is not None and not 0 <= clock < 1)):
        raise ValueError("need three readings and nonnegative errors, positive spacing and clock radius in [0,1)")
    # For r in (0,1), the residual has fixed coefficient signs.
    # Each inequality below requires a + b*r <= 0.
    lo, hi = Fraction(0), Fraction(1)
    for sign in (1, -1):
        a = sign*(y[2]-y[1])-e[2]-e[1]
        b = sign*(y[0]-y[1])-e[0]-e[1]
        if b > 0:
            hi = min(hi, -a/b)
        elif b < 0:
            lo = max(lo, -a/b)
        elif a > 0:
            return dict(status="incompatible")
    if hi <= 0 or lo >= 1 or lo > hi:
        return dict(status="incompatible")
    return dict(status="compatible", decay_fraction=[str(lo), str(hi)],
                nominal_s=[_seconds(lo, step), _seconds(hi, step)],
                lifetime_s=None if clock is None else
                [_seconds(lo, step*(1-clock)), _seconds(hi, step*(1+clock))])


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
