from fractions import Fraction as F
from itertools import combinations, product
from os_photonics import step_decay, step_train


def fits(y, e, r):
    # Independent elimination of the offset, constraining B pair by pair.
    slopes = [((y[i]-y[j]-e[i]-e[j])/(r**i-r**j),
               (y[i]-y[j]+e[i]+e[j])/(r**i-r**j))
              for i, j in combinations(range(len(y)), 2)]
    return max(a for a, b in slopes) <= min(b for a, b in slopes)


for y in product(range(3), repeat=5):
    for n in (3, 5):
        e = [0, 1, 0, 1, 0][:n]
        kw = dict(readings_K=y[:n], errors_K=e, interval_s=1)
        row = step_train.solve(**kw)
        if n == 3:
            old = step_decay.solve(**kw)
            if old["status"] == "compatible":
                a, b = map(F, old["decay_fraction"])
                x, z = map(F, row["decay_outer"])
                assert x <= a <= b <= z and max(a-x, z-b) <= F(1, 2**48)
            else:
                assert row["status"] == "incompatible"
        for t in range(1, 8):
            r = F(t, 8)
            ok = row["status"] != "incompatible"
            if ok:
                low, high = map(F, row["decay_outer"])
                ok = low <= r <= high
            assert fits(y[:n], e, r) == ok

assert step_train.solve(readings_K=[0, 3, 4], errors_K=[0]*3,
                        interval_s=1)["status"] == "unresolved"
assert step_train.solve(readings_K=[0, 4, 6, 7], errors_K=[0]*4,
                        interval_s=1)["decay_outer"] == ["1/2", "1/2"]
