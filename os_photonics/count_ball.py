"""Check trial Poisson mean endpoints using real balls before rational projection."""
from fractions import Fraction as F
from math import ceil, floor, log
from .count_limits import _mean_interval


def interval(count, *, risk, bits=96):
    """Two-sided fixed-design risk. Use a fraction or decimal string for exact allocation."""
    from flint import arb, ctx
    alpha = F(risk)
    if (type(count) is not int or not 0 <= count <= 10**12 or not F("1e-15") <= alpha < 1
            or type(bits) is not int or bits < 64):
        raise ValueError("invalid count, risk or working precision")
    proposed = tuple(map(F, _mean_interval(count, log(float(2/alpha)))))
    accepted = []
    with ctx.workprec(bits):
        threshold = (arb(2*alpha.denominator)/alpha.numerator).log()

        def outside(q, side):
            if not q and side == -1:
                return True
            if q <= 0 or (q-count)*side <= 0:
                return False
            mean = arb(q.numerator)/q.denominator
            cost = mean-count
            if count:
                cost += count*(arb(count)/mean).log()
            return cost > threshold

        for side, value in zip((-1, 1), proposed):
            if not outside(value, side):
                value = F(floor(value) if side == -1 else ceil(value))
                if not outside(value, side):
                    value = max(F(0), value+side)
                if not outside(value, side):
                    raise ArithmeticError("unresolved Poisson endpoint")
            accepted.append(value)
    return dict(proposed=proposed, bounds=tuple(accepted),
                expanded=sum(x != y for x, y in zip(proposed, accepted)))
