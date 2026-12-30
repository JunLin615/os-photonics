"""Known count tags for a whole-gate swap. #1110 comment 8235881928."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_label_risk import error_bounds, order_risk


def study(tight=False):
    method = order_risk if tight else error_bounds  # #1110 comment 8235906503
    for error in (0, 2):
        def bounds(tag):
            return method(photons=5*10**9, arms=16, dark=5, tag_ppm=tag, uncertainty_ppm=error)

        for risk in (".001", ".005"):
            target = arb(risk)
            rows = []
            for tag in (0, 1, 2, 4, 6, 8, 10, 12, 16, 32):
                lower, upper = bounds(tag)
                state = "excluded" if lower > target else "sufficient" if upper < target else "unresolved"
                rows.append(dict(ppm=tag, lower=lower, upper=upper, status=state))
            brackets = []
            for i in range(2):
                a, b = F(0), F(32)
                for _ in range(27 if tight else 22):
                    mid = (a+b)/2
                    value = bounds(mid)[i]
                    if value > target:
                        a = mid
                    elif value < target:
                        b = mid
                    else:
                        break
                assert bounds(a)[i] > target and bounds(b)[i] < target and b-a < F(".00001")
                brackets.append([float(a), float(b)])
            if tight:
                assert brackets[1][1]-brackets[0][0] < .00001
            yield dict(target=risk, error_ppm=error, lower_crossing_ppm=brackets[0],
                       upper_crossing_ppm=brackets[1], rows=rows)


if __name__ == "__main__":
    with ctx.workprec(224):
        for result in study(tight=sys.argv[1:] == ["--tight"]):
            print(json.dumps(result, default=lambda x: x.str(more=True), allow_nan=False))
