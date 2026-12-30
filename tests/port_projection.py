"""Exact cross-check against independent rational Gram-Schmidt projection."""
from fractions import Fraction
from random import Random

from os_photonics.analyzer_state import _nearest
from os_photonics._port_projection import plane, nearest

rng = Random(1267)


def number():
    return Fraction(rng.randrange(-10, 11), rng.randint(1, 20))


def check(rows):
    assert nearest(list(map(plane, rows))) == _nearest(rows)


for _ in range(600):
    data = [(tuple(number() for j in range(3)), number()) for i in range(rng.randrange(12))]
    check(data)
    if data:
        check(data+[data[0], (data[0][0], data[0][1]-1)])

for eps in (Fraction(0), Fraction(1, 10**80), Fraction(-1, 10**80)):
    check([((Fraction(-3), Fraction(-4), Fraction(0)), -5+eps)])
    check([((Fraction(0),)*3, eps)])

from os_photonics._port_projection import envelope
for size in (3, 4):
    for sign, choose in ((1, max), (-1, min)):
        rows = []
        test = envelope(rows, sign)
        for _ in range(40):
            rows.append((number(), tuple(number() for i in range(size))))
            for q in ((0,)*size, tuple(number() for i in range(size))):
                direct = choose((c+sum(a*b for a, b in zip(u, q)), c, u) for c, u in rows)
                assert test(q) == direct
