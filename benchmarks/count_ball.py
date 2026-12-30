"""Recheck the original Poisson endpoints and the resulting contrast. #7 8237300538."""
from fractions import Fraction as F
import json
from os_photonics.count_ball import interval
from os_photonics.scale_dual import system, propose, certify
from ramp_standards import exposures


def evaluate(n, args, refs, bits):
    checks = []

    def box(frame):
        result = []
        for x, y in zip(frame["ports"], frame["dark"]["ports"]):
            a, b = [interval(z, risk=F(1, 2400), bits=bits) for z in (x, y)]
            checks.extend((a, b))
            ratio = F(frame["dark"]["duration_ratio"])
            lo, hi = a["bounds"]
            u, v = b["bounds"]
            result.append((max(F(0), lo-v/ratio), hi-u/ratio))
        return result

    colors = [dict(samples=[box(row) for row in state["cells"][0].values()], reference=box(ref),
                   reference_share=[".498", ".502"], gain=[".86", "1.14"])
              for state, ref in zip(args["states"], refs)]
    model = system(colors=colors, reference_scale=[".995", "1.005"], normalizer=n)
    lo, hi = [(certify(model, propose(model, s), s)-1)/500 for s in (1, -1)]
    assert len(checks) == 24
    return dict(bounds_W=[str(lo), str(hi)], covered=lo <= F("2e-6") <= hi, positive=lo > 0,
                expanded=sum(r["expanded"] for r in checks),
                change=max(float(abs(a-b)) for r in checks for a, b in zip(r["bounds"], r["proposed"])))


if __name__ == "__main__":
    for n, sign, i, args, refs in exposures():
        if n < 10**10 and i >= 4:
            continue
        first, second = [evaluate(n, args, refs, bits) for bits in (96, 160)]
        assert first == second
        print(json.dumps(dict(n=n, sign=sign, i=i, **first), allow_nan=False))
