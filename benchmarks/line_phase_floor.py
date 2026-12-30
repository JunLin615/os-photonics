"""First loss of a signed force margin and first opposite sign. #1110 comment 8235763901."""
from fractions import Fraction as F
from pathlib import Path
import json

from flint import arb, ctx
from os_photonics.line_kernel_box import slope_table, slope_envelope
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_support import maximize_bias
from os_photonics.line_witness import certify


def study(request):
    setup = request["setup"]
    basis = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    quadrature = [dict(model, coefficients_N=model["quadrature_N"]) for model in basis]
    spectra = [spectrum(**s) for s in request["alternatives"]["spectra"]]
    points = sorted(set().union(*spectra))
    box, rate = ["-.051", "-.049"], ".001"
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    qs = (".249", ".25", ".251")
    units = {(q, t): [[certify(basis=data, limits=limits, positions=[str(t)], masses=[1],
                                mixing=q, bias=b)["force_N"][0] for data in (basis, quadrature)]
                      for b in ("0", ".25")] for t in points for q in qs}
    tables = [slope_table(data[0], points, [qs[0], qs[-1]]) for data in (basis, quadrature)]
    tail = basis[0]["remainder_N"]
    floor = arb(request["frame"]["floor_N"])

    def bound(table, weights, remainder):
        return slope_envelope(table, weights, remainder, bias_range=box, slope=rate)

    def endpoint(delta, weights):
        c, s = delta.cos(), delta.sin()
        shifted = {t: [[c*x+s*y for x, y in zip(row, col)] for row, col in
                       zip(tables[0][t], tables[1][t])] for t in points}
        return bound(shifted, weights, (abs(c)+abs(s))*tail)

    def witness(delta, weights, sign, target):
        c, s = delta.cos(), delta.sin()
        for q in qs:
            law = [[c*a+s*b for a, b in units[q, t]] for t in points]
            costs = [F(str((4*sign*(a-b)).mid().fmpq()))*weights.get(t, 0)
                     for t, (a, b) in zip(points, law)]
            _, path = maximize_bias(points, costs, box, rate)
            atoms = [a+arb(str(4*bias))*(b-a) for (a, b), bias in zip(law, path)]
            values = [sum(arb(str(m.get(t, 0)))*v for t, v in zip(points, atoms)) for m in spectra]
            if sign*values[k] < target:
                return dict(q=q, bias=list(map(str, path)), force_N=values)
        return None

    for k, (weights, sign) in enumerate(zip(spectra, (-1, 1))):
        a, b = [bound(table, weights, tail) for table in tables]
        interval = arb(0, ".01")
        derivative = sign*(-a*interval.sin()+b*interval.cos())
        assert derivative > 0 or derivative < 0
        direction = -1 if derivative > 0 else 1
        for target in (floor, -floor):
            left, right = F(0), F(".01")
            best = witness(arb(str(direction*right)), weights, sign, target)
            assert best and sign*a > target
            safe = a
            for _ in range(20):
                mid = (left+right)/2
                delta = arb(str(direction*mid))
                envelope = endpoint(delta, weights)
                if sign*envelope > target:
                    left, safe = mid, envelope
                    continue
                sample = witness(delta, weights, sign, target)
                if sample is None:
                    break
                assert sample["force_N"][k].overlaps(envelope)
                right, best = mid, sample
            yield dict(spectrum=k, nominal_sign=sign, target_N=target, derivative=derivative,
                       direction=direction, left_rad=str(left), right_rad=str(right),
                       gap_rad=str(right-left), narrow=right-left < F(".000001"),
                       left_force_N=safe, right_witness=best, positions=list(map(str, points)))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row, default=lambda x: x.str(more=True), allow_nan=False))
