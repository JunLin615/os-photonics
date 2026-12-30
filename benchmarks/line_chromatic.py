"""Fixed, linear and arbitrary wavelength bias. #1110 comment 8234306367."""
from fractions import Fraction
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def run(request):
    pair = request["alternatives"]
    frame = request["frame"]
    floor = arb(frame["floor_N"])
    basis = prepare(**request["setup"])
    a, b = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set(a) | set(b))
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    corners = [[certify(basis=basis, limits=limits, mixing=pair["mixing"], bias=bias,
                        positions=[str(t)], masses=[1])["force_N"]
                for bias in frame["bias_range"]] for t in points]

    def evaluate(measure, profile, law):
        result = arb(0)
        for t, values in zip(points, corners):
            low, high = [v[profile] for v in values]
            if law == "free":
                value = low.union(high)
            else:
                fraction = arb(str((1+law(t))/2))
                value = (1-fraction)*low+fraction*high
            result += arb(str(measure.get(t, 0)))*value
        return result

    difference = {t: b.get(t, 0)-a.get(t, 0) for t in points}
    laws = dict(center=lambda t: Fraction(0), low=lambda t: Fraction(-1),
                high=lambda t: Fraction(1), rising=lambda t: t, falling=lambda t: -t,
                free="free")
    for k in range(len(basis)):
        for name, law in laws.items():
            x, y, shared = [evaluate(m, k, law) for m in (a, b, difference)]
            if not (y-x).overlaps(shared):
                raise ArithmeticError("inconsistent signed measure")
            signs = [1 if v > floor else -1 if v < -floor else 0 for v in (x, y)]
            yield dict(profile=k, law=name, signs=signs, reversal=signs[0]*signs[1] == -1,
                       force_N=[x, y], difference_N=shared, independent_difference_N=y-x)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in run(json.loads(path.read_text())):
            print(json.dumps(row, default=lambda x: x.str(more=True), allow_nan=False))
