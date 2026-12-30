"""Independent Arb checks of standard library outward steps. #7 8237328426."""
from fractions import Fraction as F
from math import log
import json
from flint import arb, ctx
from os_photonics.count_decimal import interval
from os_photonics.count_limits import _mean_interval
from ramp_standards import exposures


def audit(n, group):
    row = interval(n, risk=F(1, 2400))
    proposed = _mean_interval(n, log(4800))
    for side, q in zip((-1, 1), row["bounds"]):
        if q == 0 and side == -1:
            continue
        mean = arb(q.numerator)/q.denominator
        cost = mean if not n else mean-n-arb(n)*(mean/n).log()
        assert side*(mean-n) > 0 and cost > arb(4800).log()
    return dict(group=group, count=n, ulps=row["ulps"],
                change=max(float(abs(q-F(p))) for q, p in zip(row["bounds"], proposed)))


def study():
    for n in [0]+[10**i for i in range(13)]:
        yield audit(n, "control")
    for n, sign, i, args, refs in exposures():
        if n < 10**10 and i >= 4:
            continue
        samples = [x for s in args["states"] for x in s["cells"][0].values()]
        for row in samples+refs:
            for k in row["ports"]+row["dark"]["ports"]:
                yield audit(k, "counts")


if __name__ == "__main__":
    with ctx.workprec(160):
        for record in study():
            print(json.dumps(record, allow_nan=False))
