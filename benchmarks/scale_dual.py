"""Recheck shared ratio extrema using rational residual penalties. #7 8237270898."""
from fractions import Fraction as F
import json
from shared_ratio import joint, exposures, signal_box
from os_photonics.scale_dual import system, propose, certify


def study():
    for n, sign, i, args, refs in exposures():
        if n < 10**10 and i >= 4:
            continue

        def box(row):
            return signal_box(ports=row["ports"], dark=row["dark"], risk=args["risk"]/6)

        groups = [dict(samples=[box(x) for x in state["cells"][0].values()], reference=box(ref),
                       reference_share=[F(".498"), F(".502")], gain=[F(".86"), F("1.14")])
                  for state, ref in zip(args["states"], refs)]
        model = system(colors=groups, reference_scale=[".995", "1.005"], normalizer=n)
        numerical = list(joint(groups, n))
        for digits in (None, 3, "zero"):
            limits = []
            for s in (1, -1):
                y = [0]*len(model[0]) if digits == "zero" else propose(model, s, digits)
                limits.append((certify(model, y, s)-1)/500)
            lo, hi = limits
            gap = max(abs(float(a)-b) for a, b in zip(limits, numerical))
            yield dict(n=n, sign=sign, i=i, digits=digits, bounds_W=list(map(str, limits)),
                       covers=lo <= F("2e-6") <= hi, positive=lo > 0, gap_W=gap, agree=gap <= 1e-12)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
