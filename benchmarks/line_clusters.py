"""Finite ramps can miss narrow mixtures. #1110 comment 8234399078."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_metamer import mix, moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify
from os_photonics.split_exposure import shared

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_extra import designs
from line_offset import encode


def clusters():
    t = [F(i, 100000) for i in (-3, -2, -1, 1, 2, 3)]
    weights = {x: 1/prod(x-y for y in t if y != x) for x in t}
    for sign in (-1, 1):
        points = [x for x in t if sign*weights[x] > 0]
        yield spectrum(points, [abs(weights[x]) for x in points])


def run(request):
    pair, frame = request["alternatives"], request["frame"]
    base = [spectrum(**s) for s in pair["spectra"]]
    lumps = list(clusters())
    basis = prepare(**request["setup"])
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    unit = {t: certify(basis=basis, limits=limits, mixing=pair["mixing"], bias=pair["bias"],
                       positions=[str(t)], masses=[1])["force_N"]
            for t in sorted(set().union(*base, *lumps))}

    def force(m, k):
        return sum(arb(str(p))*unit[t][k] for t, p in m.items())

    moved = F(1, 100)

    def replace(m, lump):
        out = dict(m)
        out[F(1, 1000)] -= moved
        assert min(out.values()) > 0
        out.update({t: p*moved for t, p in lump.items()})
        return out

    x, y = [sum(force(replace(m, l), 0) for l in lumps)/2 for m in base]
    weight = F(float(x/(x-y)))
    common = mix(*base, weight)
    spectra = [replace(common, l) for l in lumps]
    assert moments(spectra[0]) == moments(spectra[1])
    _, m, v, w = moments(spectra[0])
    calibration = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                         red_pairs=[[f, f] for f in ((1+m)/2, v, (1+w)/2)],
                         alpha=frame["alpha"], nominal_counts=pair["nominal_counts"])
    responses = {}
    for name, response in designs():
        a, b = [sum(p*response(t) for t, p in s.items()) for s in spectra]
        assert isinstance(a, F) and isinstance(b, F)
        responses[name] = str(b-a)
    values = [[force(s, k) for s in spectra] for k in (0, 1)]
    floor = arb(frame["floor_N"])
    signs = [[1 if v > floor else -1 if v < -floor else 0 for v in row] for row in values]
    return dict(status=calibration["status"], weight=str(weight), power_moved=str(moved),
                response_change=responses, signs=signs, force_N=values,
                request=dict(request, alternatives=dict(pair, spectra=list(map(encode, spectra)))))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        result = run(json.loads(path.read_text()))
        print(json.dumps(result, default=lambda x: x.str(more=True), allow_nan=False))
