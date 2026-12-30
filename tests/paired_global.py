from fractions import Fraction as F
from os_photonics.paired_global import solve


def check(values):
    return solve(source="synthetic", kind="synthetic", budget_source="exact",
                 rows=[dict(A=x, B=y, error_A=0, error_B=0)
                       for x, y in zip((.2, .6, .8), values)])


# f(x)=.8x+.1x²−.2(x−.4)₊²
r = check([.164, .508, .672])
assert r["status"] == "bounded"
assert F(r["lower"]) <= F(1, 5) <= F(r["upper"])
assert F(r["upper"])-F(r["lower"]) < F(1, 10**12)
assert check([.2, .6, .8])["status"] == "attained"
assert check([.8, .6, .2])["status"] == "unresolved"
