"""Common spectral zero point, #1110 comment 8238363732."""
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_registration import slope
from os_photonics.line_triangle import average
from os_photonics.line_uniform import response


def best(values):
    # Maximize the minimum of the two signed lower bounds on each
    # segment. Test endpoints and the possible line intersection.
    result = None
    for sign in (-1, 1):
        margins = [[F(str((s*z).lower().fmpq())) for s, z in zip((sign, -sign), pair)]
                   for pair in values]
        for i, j in combinations(range(len(values)), 2):
            a, b = margins[i]
            c, d = margins[j]
            weights = [F(0), F(1)]
            if a-b != c-d:
                w = (d-c)/(a-b-c+d)
                if 0 < w < 1:
                    weights.append(w)
            for w in weights:
                score = min(w*a+(1-w)*c, w*b+(1-w)*d)
                item = (score, i, j, w)
                if result is None or item > result:
                    result = item
    return result


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    kernels = [response(model[key], options["mixing"], options["bias"])
               for key in ("coefficients_N", "quadrature_N")]
    floor = F(request["frame"]["floor_N"])
    h, g = F(".0005"), F(".001")
    centers = list(map(F, ("0", "-.0004", ".0004", "-.25", ".25", "-.75", ".75")))
    unit = F(1, 10**12)
    for radius in ("0", ".001"):
        for n in (256, 1024):
            budget = slope(cosine=kernels[0], sine=kernels[1], remainder_N=model["remainder_N"],
                           radius_rad=radius, transition=g, panels=n)
            a, b = [F(str(budget[key].upper().fmpq())) for key in ("slope_N", "residual_N")]
            yield dict(radius_rad=radius, panels=n, sufficient=str(
                       ((floor-b)//(a*unit))*unit), **{k: str(v) for k, v in budget.items()})

    def evaluate(d):
        values = []
        for x in centers:
            pair = []
            for delta in (-d, d):
                # X=x+delta+h*U. Subtracting the true zero offset recovers
                # exactly the same triangular component in either record.
                t = (x+delta)/(1-h)
                assert abs(t) <= 1 and (1-h)*t-delta == x
                pair.append(average(kernels[0], t, h, g)+arb(0, model["remainder_N"]))
            values.append(pair)
        return best(values)

    lo, hi = 0, 10**8
    assert evaluate(lo)[0] <= floor < evaluate(hi*unit)[0]
    while hi-lo > 1:
        mid = (lo+hi)//2
        if evaluate(mid*unit)[0] > floor:
            hi = mid
        else:
            lo = mid
    _, i, j, w = evaluate(hi*unit)
    pairs = []
    for delta in (-hi*unit, hi*unit):
        pairs.append([sum(arb(str(p))*average(kernel, (centers[k]+delta)/(1-h), h, g)
                          for k, p in ((i, w), (j, 1-w)))+arb(0, model["remainder_N"])
                      for kernel in kernels])
    for radius in ("0", ".001"):
        values = [phase_interval(a, b, radius) for a, b in pairs]
        text, signs = render_force(values, arb(str(floor)))
        if radius == "0":
            assert sorted(signs) == [-1, 1]
        yield dict(radius_rad=radius, centers=[str(centers[k]) for k in (i, j)],
                   first_weight=str(w), shift=str(hi*unit), previous_unresolved=str(lo*unit),
                   signs=signs, force_N=text)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
