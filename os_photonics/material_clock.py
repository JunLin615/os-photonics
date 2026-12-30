"""Project joint positive heat and timing ratios without gridding materials."""
from fractions import Fraction
from math import inf, nextafter


def _out(x, upper):
    y = float(x)
    if (upper and y < x) or (not upper and y > x):
        y = nextafter(y, inf if upper else -inf)
    if not -inf < y < inf:
        raise ArithmeticError("ratio outside floating range")
    return y


def project(*, boxes, conductivity, capacity, power, clock, lifetime, decay, forecast_clock=(1, 1)):
    """Tight coordinate projections per input rectangle, with outward conversion.

    All priors are positive factors relative to nominal. decay bounds f/tau.
    Input and common boxes contain (fk/C - 1, p/k) endpoint pairs.
    External boxes use (forecast_clock*k/C - 1, p/k). Preserve the box index for pairing.
    """
    # Nodes are 1, k, C, p, C/f, C*tau/f and C/forecast_clock. d[i][j] bounds node i / node j.
    n = 7
    base = [[Fraction(1) if i == j else None for j in range(n)] for i in range(n)]

    def add(d, i, j, limits, offset=0):
        a, b = (Fraction(x)+offset for x in limits)
        if not 0 < a <= b:
            raise ValueError("expected ordered positive ratios")
        d[i][j], d[j][i] = b, 1/a

    for i, j, limits in ((1, 0, conductivity), (2, 0, capacity), (3, 0, power),
                         (2, 4, clock), (5, 4, lifetime), (2, 5, decay),
                         (2, 6, forecast_clock)):
        add(base, i, j, limits)

    result = []
    for index, (lo, hi, x, y) in enumerate(boxes):
        d = [row.copy() for row in base]
        add(d, 1, 4, (lo, hi), 1)
        add(d, 3, 1, (x, y))
        for k in range(n):
            for i in range(n):
                if d[i][k] is None:
                    continue
                for j in range(n):
                    if d[k][j] is not None:
                        product = d[i][k]*d[k][j]
                        if d[i][j] is None or product < d[i][j]:
                            d[i][j] = product
            if any(d[i][i] < 1 for i in range(n)):
                break
        else:
            def pair(i, j, offset=0):
                return [_out(1/d[j][i]-offset, False), _out(d[i][j]-offset, True)]

            amp = pair(3, 1)
            result.append(dict(index=index, common=pair(1, 4, 1)+amp,
                               external=pair(1, 6, 1)+amp, clock=pair(2, 4),
                               lifetime=pair(5, 4), conductivity=pair(1, 0),
                               capacity=pair(2, 0), power=pair(3, 0)))
    return result
