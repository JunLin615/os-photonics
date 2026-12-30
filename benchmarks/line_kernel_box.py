"""Simultaneous calibrated kernel variations. #1110 comment 8235023563."""
from decimal import Decimal
import json
from pathlib import Path
from flint import arb, ctx
from os_photonics.line_kernel_box import curves, envelope
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def study(request):
    pair = request["alternatives"]
    center = Decimal(pair["mixing"])
    frame = request["frame"]
    biases = frame["bias_range"]
    floor = arb(frame["floor_N"])
    basis = prepare(**request["setup"])
    first, second = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set(first) | set(second))
    diff = {t: second.get(t, 0)-first.get(t, 0) for t in points}
    kernels = [curves(model, points, biases) for model in basis]
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    cache = {}

    def sign(v):
        return 1 if v > floor else -1 if v < -floor else 0

    for radius in ("0", ".0001", ".001", ".01", ".05"):
        low, high = center-Decimal(radius), center+Decimal(radius)
        mixing = list(map(str, (low, high)))
        for k, model in enumerate(basis):
            a, b, shared = [envelope(kernels[k], weights, mixing, model["remainder_N"])
                            for weights in (first, second, diff)]
            checks = []
            for q in (low, center, high):
                for bias in biases:
                    if (q, bias) not in cache:
                        cache[q, bias] = [certify(basis=basis, limits=limits, mixing=str(q), bias=bias,
                                                 **s)["force_N"] for s in pair["spectra"]]
                    x, y = [v[k] for v in cache[q, bias]]
                    checks.append(dict(q=str(q), bias=bias, force_N=[x, y], signs=[sign(x), sign(y)],
                                       covered=a.contains(x) and b.contains(y),
                                       overlaps=a.overlaps(x) and b.overlaps(y) and shared.overlaps(y-x)))
            yield dict(radius=radius, profile=k, mixing=mixing, force_N=[a, b], signs=[sign(a), sign(b)],
                       difference_N=shared, independent_difference_N=b-a, checks=checks)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for record in study(json.loads(path.read_text())):
            print(json.dumps(record, default=lambda x: x.str(more=True), allow_nan=False))
