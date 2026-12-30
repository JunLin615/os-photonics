"""A sufficient bias budget and explicit counterexamples. #1110 comment 8235056816."""
from decimal import Decimal, localcontext
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_kernel_box import curves, envelope
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_witness import certify


def study(request):
    pair = request["alternatives"]
    center = Decimal(pair["mixing"])
    frame = request["frame"]
    floor = arb(frame["floor_N"])
    biases = frame["bias_range"]
    basis = prepare(**request["setup"])
    spectra = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set().union(*spectra))
    kernel = curves(basis[0], points, biases)
    tail = basis[0]["remainder_N"]
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    direct = {}

    def atom(q, t, bias):
        key = q, t, bias
        if key not in direct:
            direct[key] = certify(basis=basis, limits=limits, mixing=str(q), bias=bias,
                                  positions=[str(t)], masses=[1])["force_N"][0]
        return direct[key]

    for mode in ("constant", "local"):
        if mode == "local":
            curves_to_bound = [kernel]
        else:
            curves_to_bound = [{t: [v[j], v[j]] for t, v in kernel.items()} for j in (0, 1)]

        def sufficient(radius):
            span = [str(center-radius), str(center+radius)]
            for curve in curves_to_bound:
                a, b = [envelope(curve, s, span, tail) for s in spectra]
                if not (a < -floor and b > floor):
                    return False
            return True

        def witness(radius):
            for q in (center-radius, center+radius):
                for maximize in (False, True):
                    if mode == "constant":
                        law = dict.fromkeys(points, biases[int(maximize)])
                    else:
                        law = {}
                        for t, (a, b) in kernel.items():
                            delta = (b-a)(arb(str(q)))
                            law[t] = biases[int((float(delta) > 0) == maximize)]
                    forces = [sum(arb(str(p))*atom(q, t, law[t]) for t, p in s.items()) for s in spectra]
                    if forces[0] > -floor or forces[1] < floor:
                        text, signs = render_force(forces, floor)
                        return dict(q=str(q), bias={str(t): b for t, b in law.items()},
                                    force_N=text, signs=signs, same=signs[0]*signs[1] == 1)
            return None

        zero, cap = Decimal(0), Decimal(".01")
        assert sufficient(zero) and witness(cap) is not None
        low, high = zero, cap
        for _ in range(24):
            mid = (low+high)/2
            if sufficient(mid):
                low = mid
            else:
                high = mid
        safe = low
        low, high = zero, cap
        for _ in range(24):
            mid = (low+high)/2
            if witness(mid) is None:
                low = mid
            else:
                high = mid
        assert safe < high
        yield dict(mode=mode, sufficient=str(safe), fails_by=str(high), witness=witness(high),
                   at_001=witness(Decimal(".001")), at_01=witness(cap))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224), localcontext() as decimal:
        decimal.prec = 48
        for record in study(json.loads(path.read_text())):
            print(json.dumps(record, allow_nan=False))
