"""Integrate the exact signed CDF directly across partially overlapping shutters."""
from fractions import Fraction as F
from os_photonics.guided_gate_signed import ordered_shifts, signed_cost


def direct(p, n, t, a):
    def cdf(gate, z):
        x, w = gate
        return min(F(1), max(F(0), (z-x)/w+F(1, 2)))

    def value(z):
        return (1+a)*cdf(p, z)-a*cdf(n, z)

    edges = sorted({t, *(x+s*w/2 for x, w in (p, n) for s in (-1, 1))})
    area = F(0)
    for l, r in zip(edges, edges[1:]):
        u, v = value(l)-(l >= t), value(r)-(l >= t)
        if u*v < 0:
            area += (u*u+v*v)*(r-l)/(2*abs(u-v))
        else:
            area += (abs(u)+abs(v))*(r-l)/2
    return area


def run():
    count = 0
    for sign in (-1, 1):
        for w, v in ((F(1), F(1)), (F(1), F(2)), (F(2), F(1))):
            x, y = sign*w/2, -sign*v/2
            p, n = (x, w, F(1, 4)), (y, v, F(1, 4))
            ends, away = ordered_shifts(p, n)
            for a in (F(1, 4), F(1, 2), F(1), F(2), F(4), F(1, 32)):
                for tick in (-8, -1, 0, 1, 4, 8):
                    t = F(tick, 4)
                    ceiling = max(signed_cost(end, away, (t, t), a) for end in ends)
                    for i in range(-2, 3):
                        actual = (x+F(i, 8), w)
                        reference = signed_cost(actual, away, (t, t), a)
                        assert reference == direct(actual, away, t, a) <= ceiling
                        for j in range(-2, 3):
                            other = (y+F(j, 8), v)
                            assert direct(actual, other, t, a) <= reference
                            count += 1
    assert count == 5400
    assert ordered_shifts((1, 1, 1), (0, 1, 0)) is None
    assert ordered_shifts((1, 1, 0), (0, 1, 2)) is None
    # Without order, a gate moving past the positive gate may be worse.
    pos = (F(1), F(1))
    assert direct(pos, (F(2), F(1)), F(4), F(1)) < direct(pos, (F(-2), F(1)), F(4), F(1))
    pos = (F(1, 8), F(1))
    assert direct(pos, (F(2), F(1)), F(4), F(1)) > direct(pos, (F(-2), F(1)), F(4), F(1))


if __name__ == "__main__":
    run()
