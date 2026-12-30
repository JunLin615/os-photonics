"""An additional complementary measurement for a frozen spectral pair. #1110 comment 8234383448."""
from fractions import Fraction as F
from math import ceil, log, log1p
from pathlib import Path
import json
import sys
from os_photonics.line_likelihood import compare
from os_photonics.line_metamer import spectrum, moments


def red_test(red, n):
    p, q = sorted(red)
    a = n*min(1, p+F(1, 10000))*F(1001, 1000)**2+23
    b = n*max(0, q-F(1, 10000))*F(999, 1000)**2+23
    if a >= b:
        return dict(status="overlap")
    # Choose upper spectrum when count >= cutoff. Bound P_a[X>=cutoff]
    # and P_b[X<=cutoff-1] using the appropriate one-sided tails.
    cutoff = ceil(float(b-a)/log1p(float((b-a)/a)))

    def cost(k, mu):
        return float(mu-k)+k*log1p(float((k-mu)/mu))

    if cutoff <= a or cutoff-1 >= b:
        return dict(status="unresolved")
    exponent = min(cost(cutoff, a), cost(cutoff-1, b))
    return dict(status="sufficient" if exponent >= -log(.005) else "unresolved",
                cutoff=cutoff, exponent=exponent)


def designs():
    yield "quartic", lambda t: t**4
    for h in (F(1, 4), F(1, 100), F(1, 1000)):
        yield str(h), lambda t, h=h: (F(1)+max(-1, min(1, t/h)))/2
    yield "sign", lambda t: F(1+(t > 0)-(t < 0), 2)


def row_id(r):
    return r["index"], r["candidate"], r["profile"]


def study(equal, offsets):
    repairs = {row_id(r): r for r in offsets}
    for row in equal:
        spectra = row["extrema"] if row["reversal"] else repairs.pop(row_id(row))["spectra"]
        pair = [spectrum(s["positions"], s["masses"]) for s in spectra]
        assert moments(pair[0]) == moments(pair[1])
        for name, response in designs():
            red = [sum(p*response(t) for t, p in m.items()) for m in pair]
            for n in (10**6, 10**9):
                means = [[23+n*p for p in red], [31+n*(1-p) for p in red]]
                # No observed frame. Only use the planning bounds.
                bound = compare(means=means, counts=[0, 0], risk=.005, repetitions=[1])["bounds"][0]
                yield dict(pair=row_id(row), design=name, nominal=n, red=list(map(str, red)),
                           equal=red[0] == red[1], known=bound, bounded=red_test(red, n))
    if repairs:
        raise ValueError("unused mixture repairs")


if __name__ == "__main__":
    with Path(sys.argv[1]).open() as stream:
        for row in study(map(json.loads, sys.stdin), map(json.loads, stream)):
            print(json.dumps(row, allow_nan=False))
