"""A shared spectral bias with bounded slope. #1110 comment 8235104393."""
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_kernel_box import bias_vertices, controls, curves
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_witness import certify


def study(request):
    pair, frame = request["alternatives"], request["frame"]
    floor = arb(frame["floor_N"])
    biases = frame["bias_range"]
    lo, hi = map(F, biases)
    spectra = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set().union(*spectra))
    basis = prepare(**request["setup"])
    kernel = curves(basis[0], points, biases)
    degree = len(basis[0]["coefficients_N"])-1
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    center = Decimal(pair["mixing"])

    def atom(q, t, bias):
        return certify(basis=basis, limits=limits, mixing=str(q), bias=bias,
                       positions=[str(t)], masses=[1])["force_N"][0]

    for radius in (".001", ".002"):
        ends = (center-Decimal(radius), center+Decimal(radius))
        left, right = [arb(str(q)) for q in ends]
        tables = [[controls(p, left, right, degree) for p in kernel[t]] for t in points]
        direct = [[[atom(q, t, b) for b in biases] for t in points] for q in ends]
        for rate in ("0", ".001", ".01", ".1", "1"):
            vertices = bias_vertices(points, biases, rate)
            hulls = [None, None]
            best = {}
            for vertex in vertices:
                offsets = [arb(str((b-lo)/(hi-lo))) for b in vertex]
                for k, s in enumerate(spectra):
                    weights = [arb(str(s.get(t, 0))) for t in points]
                    for i in range(degree+1):
                        c = sum(p*((1-r)*x[i]+r*y[i]) for p, r, (x, y) in zip(weights, offsets, tables))
                        hulls[k] = c if hulls[k] is None else hulls[k].union(c)
                        if i in (0, degree):
                            slot = (k, int(i == degree))
                            score = float(c)*(1-2*k)
                            if slot not in best or score > best[slot][0]:
                                best[slot] = (score, vertex, offsets)
            values = [h+arb(0, basis[0]["remainder_N"]) for h in hulls]
            text, signs = render_force(values, floor)
            witnesses = []
            for (k, side), (_, vertex, offsets) in best.items():
                law = [((1-r)*x+r*y) for r, (x, y) in zip(offsets, direct[side])]
                force = [sum(arb(str(s.get(t, 0)))*x for t, x in zip(points, law)) for s in spectra]
                assert all(a.overlaps(b) for a, b in zip(values, force))
                raw, tag = render_force(force, floor)
                witnesses.append(dict(profile_index=0, target_spectrum=k, q=str(ends[side]),
                                      bias={str(t): str(b) for t, b in zip(points, vertex)},
                                      force_N=raw, signs=tag, failure=force[0] > -floor or force[1] < floor))
            yield dict(radius=radius, rate=rate, vertices=len(vertices), force_N=text, signs=signs,
                       witnesses=witnesses)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for record in study(json.loads(path.read_text())):
            print(json.dumps(record, allow_nan=False))
