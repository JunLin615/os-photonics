"""Does the force ordering actually reverse? #1110 comment 8235674557."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

from flint import arb, ctx
from os_photonics.line_kernel_box import slope_envelope, slope_table
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_support import maximize_bias
from os_photonics.line_witness import certify


def study(request, refine=False):
    basis = prepare(**request["setup"])
    pair = request["alternatives"]
    s1, s2 = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set(s1) | set(s2))
    weights = {t: s2.get(t, 0)-s1.get(t, 0) for t in points}
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    qs = (".249", ".25", ".251")
    box, rate = ["-.051", "-.049"], ".001"
    floor = arb(request["frame"]["floor_N"])
    widths = list(map(F, ("0", ".001", ".002", ".01", ".1", ".2", "1456/6225", ".24", ".25")))
    unit = {(q, t): [certify(basis=basis, limits=limits, positions=[str(t)], masses=[1],
                             mixing=q, bias=b)["force_N"] for b in (0, ".25")]
            for q in qs for t in points}

    def scale(t, g):
        return arb(str(weights[t]*min(1, abs(t)/g))) if g else arb(str(weights[t]))

    def witness(q, k, g):
        coeff = []
        for t in points:
            a, b = unit[q, t]
            coeff.append(F(str((4*scale(t, g)*(a[k]-b[k])).mid().fmpq())))
        _, path = maximize_bias(points, coeff, box, rate)
        return path

    def evaluate(q, k, g, path):
        total = arb(0)
        for t, bias in zip(points, path):
            a, b = unit[q, t]
            fraction = arb(str(4*bias*min(1, abs(t)/g))) if g else arb(str(4*bias))
            total += arb(str(weights[t]))*(a[k]+fraction*(b[k]-a[k]))
        return total

    for k, model in enumerate(basis):
        table = slope_table(model, points, [qs[0], qs[-1]])
        def bound(g):
            return slope_envelope(table, weights, model["remainder_N"], bias_range=box,
                                  slope=rate, half_width=g)

        def bracket(target):
            left, right = F(".1"), F(".2")
            assert bound(left) > target
            best = None
            for j in range(19):
                test = right if not j else (left+right)/2
                result = bound(test)
                if result > target:
                    left = test
                    continue
                for q in qs:
                    path = witness(q, k, test)
                    value = evaluate(q, k, test, path)
                    if value < target:
                        best = dict(q=q, bias=list(map(str, path)), difference_N=value)
                        right = test
                        break
                else:
                    break
            assert best is not None
            return dict(left=str(left), right=str(right), left_difference_N=bound(left),
                        gap=str(right-left), narrow=right-left < F(".000002"), witness=best)

        previous = None
        for g in widths:
            hull = bound(g)
            samples = []
            for q in qs:
                path = witness(q, k, g)
                value = evaluate(q, k, g, path)
                assert value.overlaps(hull)
                samples.append(dict(q=q, bias=list(map(str, path)), difference_N=value))
            assessments = []
            for target in (arb(0), floor):
                result = dict(target_N=target, above=hull > target,
                              below=any(s["difference_N"] < target for s in samples))
                if previous and previous[1] > target and result["below"]:
                    start, old = previous
                    if refine:  # #1110 comment 8235694488
                        result["refinement"] = bracket(target)
                    # In x=1/g the chord between lower bounds is still
                    # a lower bound for every fixed admissible law.
                    def crossing(a, b):
                        x, y = arb(str(1/start)), arb(str(1/g))
                        return 1/(x+(target-a)/(b-a)*(y-x))
                    result["earliest_outer"] = crossing(old.lower(), hull.lower())
                    for sample in samples:
                        if sample["difference_N"] < target:
                            initial = evaluate(sample["q"], k, start, map(F, sample["bias"]))
                            sample.setdefault("crossings", []).append(
                                dict(target_N=target, width=crossing(initial, sample["difference_N"])))
                assessments.append(result)
            yield dict(profile=k, width=str(g), difference_N=hull, witnesses=samples,
                       assessments=assessments, positions=list(map(str, points)))
            previous = g, hull


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text()), refine=sys.argv[1:] == ["--refine"]):
            print(json.dumps(row, default=lambda x: x.str(more=True), allow_nan=False))
