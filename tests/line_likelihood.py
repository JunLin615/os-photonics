"""Independent small-count sums and support checks."""
from math import exp, factorial, isclose, log, sqrt
from os_photonics.line_likelihood import compare


def trial(a, b, n=2):
    return compare(means=[[a, b]], counts=[n], risk=.005, repetitions=[1, 2, 4, 16])


def pmf(n, mu):
    return exp(-mu)*mu**n/factorial(n)


out = trial(1, 4)
assert isclose(out["log_ratio"], log(pmf(2, 4)/pmf(2, 1)))
assert isclose(exp(-out["negative_log_affinity"]),
               sum(sqrt(pmf(i, 1)*pmf(i, 4)) for i in range(70)))
assert out["sufficient_repetitions"] == 11
assert [r["status"] for r in out["bounds"]] == [
    "impossible", "impossible", "unresolved", "sufficient"]
assert trial(0, 0, 0)["sufficient_repetitions"] is None
assert trial(0, 1)["impossible_indices"] == [0]
assert trial(1, 0)["log_ratio"] is None
assert trial(0, 2, 0)["log_ratio"] == -2
assert trial(1, "100000000000000001/100000000000000000")["negative_log_affinity"] > 0
for args in [(0, 0), (-1, 1), (1, 1, -1), (1, 2, True)]:
    try:
        trial(*args)
    except ValueError:
        continue
    raise AssertionError(args)
