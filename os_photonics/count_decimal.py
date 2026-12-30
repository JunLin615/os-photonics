"""Standard library outward Poisson mean bounds with exact risk allocation."""
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from math import log, ulp
from .count_limits import _mean_interval


def interval(count, *, risk):
    """Enclose fixed-design two-sided Poisson mean limits as fractions."""
    alpha = F(risk)
    if type(count) is not int or not 0 <= count <= 10**12 or not F("1e-15") <= alpha < 1:
        raise ValueError("invalid count or risk")
    proposed = _mean_interval(count, log(float(2/alpha)))
    bounds, moves = [], []
    with localcontext(Context(prec=60, rounding=ROUND_CEILING)) as ctx:
        # Decimal.ln is correctly rounded to nearest, independent of the
        # context rounding mode. Move one decimal neighbor after the log.
        threshold = (Decimal(2*alpha.denominator)/Decimal(alpha.numerator)).ln().next_plus()
        ctx.rounding = ROUND_FLOOR

        def outside(q, side):
            if not q and side < 0:
                return True
            if q <= 0 or (q-count)*side <= 0:
                return False
            mean = Decimal(q.numerator)/Decimal(q.denominator)
            cost = mean-count
            if count:
                ratio = Decimal(count*q.denominator)/Decimal(q.numerator)
                cost += count*ratio.ln().next_minus()
            return cost > threshold

        for side, value in zip((-1, 1), proposed):
            step = F(ulp(value))
            candidate = F(value)
            distance = 0
            while not outside(candidate, side):
                distance = 2*distance if distance else 1
                if distance > 2**64:
                    raise ArithmeticError("unresolved Poisson mean")
                candidate = max(F(0), F(value)+side*distance*step)
            bounds.append(candidate)
            moves.append(distance)
    return dict(bounds=tuple(bounds), ulps=tuple(moves))
