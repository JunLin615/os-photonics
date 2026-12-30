"""One additional monitor for opposite-sign pairs, #1110 comment 8236744165."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys

from os_photonics.line_free import triangle_red
from os_photonics.split_exposure import fit, shared


def simpson(t, h, r):
    c = (1-h)*t
    knots = sorted({c, c-h, c+h} | {x for x in (-r, r) if abs(x-c) < h})

    def f(x):
        return (h-abs(x-c))*max(0, min(1, (1+x/r)/2))/h**2

    return sum((hi-lo)*(f(lo)+4*f((lo+hi)/2)+f(hi))/6 for lo, hi in zip(knots, knots[1:]))


def twins(stream):
    found = set()
    for row in map(json.loads, stream):
        signs = row["signs"]
        if row["profile"] != 0 or not (1 in signs and -1 in signs):
            continue
        h, g = F(row["h"]), F(row["g"])
        assert (h, g) not in found
        found.add((h, g))
        for r in map(F, (".001", ".002", ".01", ".1", "1")):
            reds = [triangle_red(s, h, r) for s in row["centers"]]
            for s, red in zip(row["centers"], reds):
                assert red == sum(F(p)*simpson(F(t), h, r) for t, p in s.items())
            for i, j in product(range(len(reds)), repeat=2):
                if signs[i] == 1 and signs[j] == -1:
                    yield dict(h=str(h), g=str(g), ramp=str(r), positive=i, negative=j), (reds[i], reds[j])
    assert found == set(product(map(F, (".0001", ".0005")), map(F, ("0", ".001")))) | {(F(".001"), 0)}


def study(stream, template):
    for case, pair in twins(stream):
        for truth, x in enumerate(pair):
            for n in (10**4, 10**6, 10**8, 10**10):
                counts = [round(n*x+20), round(n*(1-x)+30)]
                channel = dict(template, counts=counts, dark_counts=[200, 300], dark_duration_ratio=10)
                options = dict(channels=[channel], alpha=.005)
                fits = [fit(**options, red_fractions=[p], nominal_range=[n, n])["status"] == "compatible"
                        for p in pair]
                joint = shared(**options, red_pairs=[pair], nominal_counts=n)["status"] == "compatible"
                assert fits[truth] and (not joint or all(fits))
                yield dict(case, red=list(map(str, pair)), truth=truth, nominal=n, counts=counts,
                           alternative=fits[1-truth], shared=joint)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    for row in study(sys.stdin, json.loads(path.read_text())["frame"]["linear"]):
        print(json.dumps(row))
