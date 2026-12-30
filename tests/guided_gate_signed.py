"""Exact extremizers, mirrored gates and a held weight."""
from fractions import Fraction as F
from os_photonics.guided_gate_signed import signed_cost, optimal


def run():
    for sign in (-1, 1):
        pos, neg = (F(sign, 2), 1), (F(-sign, 2), 1)
        for a in (F(1, 4), F(1, 2), F(1), F(2), F(4), F(3, 5), F(7, 3)):
            domain = (-1, 1)
            ceiling = signed_cost(pos, neg, domain, a)
            for j in range(-12, 13):
                t = F(j, 12)
                target = (sign*t, sign*t)
                value = signed_cost(pos, neg, target, a)
                assert value <= ceiling
                # Slope +1, -1, +1, clipped to the two gates.
                h = min(a/(1+a), max(0, t))
                def power(u):
                    return F(3)+u-2*max(0, min(t, u)-h)
                def mean(points):
                    return sum((power(x)+power(y))*(y-x)/2 for x, y in zip(points, points[1:]))
                p = mean([0, h, max(0, t), 1])
                n = mean([-1, 0])
                assert value == (1+a)*p-a*n-power(t), (sign, t, a, value, p, n, power(t))
                penalty = 1-(p-n)
                bound = optimal(sign*t, pos[0], F(1), sign, penalty, p, F(1))
                assert 0 <= power(t)-bound < F(1, 2**62)
                for k in range(-12, 13):
                    at = optimal(sign*F(k, 12), pos[0], F(1), sign, penalty, p, F(1))
                    l = optimal(-1, pos[0], F(1), sign, penalty, p, F(1))
                    r = optimal(1, pos[0], F(1), sign, penalty, p, F(1))
                    assert at+F(1, 2**62) >= min(l, r)
                if t == 1:
                    assert p-signed_cost(pos, neg, target, 0) < power(t)
            assert signed_cost(pos, neg, (sign, sign), a) == F(1, 2)+a-a/(1+a)
    try:
        signed_cost((0, 2), (1, 1), (0, 1), 1)
    except ValueError:
        return
    raise AssertionError("overlapping gates accepted")


if __name__ == "__main__":
    run()
