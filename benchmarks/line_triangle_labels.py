"""Whole-gate ambiguity over fourth-monitor mixtures, #1110 comment 8237042547."""
from fractions import Fraction as F
from itertools import permutations
import json
import sys

from os_photonics.split_law import match_gates


def schedule(p):
    return [F(".25")+p/2, F(".98")-p/2, F(".615")]


def brute(first, second, n, e, d):
    def distance(p, q):
        # Both split shifts shrink the nominal difference by at most .0002.
        # At equality all remaining calibration values can be shared.
        lo, hi = sorted((p, q))
        lo += F(".0001")
        hi -= F(".0001")
        if lo >= hi:
            return 0
        red = n*(hi*(1-e)**2-lo*(1+e)**2)-d-min(d, 20)
        blue = n*((1-lo)*(1-e)-(1-hi)*(1+e))-d-min(d, 30)
        return max(0, red, blue)

    return min(max(distance(p, q) for p, q in zip(first, order)) for order in permutations(second))


def study(stream):
    count = 0
    for row in map(json.loads, stream):
        if row["nominal"] != 10**6 or row["truth"] != 0:
            continue
        case = {k: row[k] for k in ("h", "g", "ramp", "positive", "negative")}
        a, b = map(schedule, map(F, row["red"]))
        for n in (10**6, 10**8):
            for ppm in (0, 1000, 10000):
                e = F(ppm, 10**6)
                for d in (0, 20, 200, 2000):
                    result = match_gates(first=a, second=b, nominal_counts=n, relative_error=e,
                                         split_error=".0001", dark_means=(20, 30), dark_change=d)
                    gap = F(result["gap_counts"])
                    assert gap == brute(a, b, n, e, d) <= F(result["known_gap_counts"])
                    assert gap == max(F(w["gap_counts"]) for w in result["witnesses"])
                    count += 1
                    yield dict(case, nominal=n, ppm=ppm, drift=d, **result)
    assert count == 2400


if __name__ == "__main__":
    for row in study(sys.stdin):
        print(json.dumps(row))
