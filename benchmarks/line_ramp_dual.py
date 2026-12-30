"""Fourth-monitor bounds on arbitrary input laws, #1110 comment 8237977530."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.optimize import linprog

from os_photonics.line_common_phase import phase_interval
from os_photonics.line_free import broaden, triangle_red
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_ramp_dual import certify
from os_photonics.line_readback import render_force
from os_photonics.line_slice import opposite
from os_photonics.line_triangle import quadratures, vertices
from os_photonics.line_uniform import response


def proposals(pair, target, red):
    # The linear program proposes coefficients only. Cover all points
    # including the unsampled ones with an Arb polynomial residual.
    x = np.r_[np.linspace(-1, 1, 1025), -.001, .001]
    rho = np.clip(x/.001, -1, 1)
    basis = np.column_stack([1+0*x, x, x*x, x**3, (1+rho)/2])
    f, g = [np.polynomial.polynomial.polyval(x, [float(c)*1e24 for c in a]) for a in pair]
    for side in (-1, 1):
        result = linprog(side*np.array([*target, red], dtype=float), -side*basis,
                         -side*(f+rho*g), bounds=(None, None))
        assert result.success
        yield [F(float(z))/10**24 for z in result.x]


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    original = [spectrum(**s) for s in options["spectra"]]
    target = moments(original[0])
    assert target == moments(original[1])
    points = set().union(*original)
    h, g = F(".0005"), F(".001")
    floor = request["frame"]["floor_N"]
    args = options["mixing"], options["bias"]
    spectra = vertices(sorted(points), target, h)
    direct = quadratures(model, spectra, h, g, *args)
    for i, s in enumerate(spectra):
        p = triangle_red(s, h, g)
        limits = {256: [], 1024: []}
        for key in ("coefficients_N", "quadrature_N"):
            kernel = response(model[key], *args)
            coeffs = list(proposals(kernel, target, p))
            for n, column in limits.items():
                bounds = [certify(response=kernel, target=target, red=p, transition=g, ramp=g,
                                  coefficients=c, panels=n, remainder=model["remainder_N"])
                          for c in coeffs]
                bound = bounds[0].intersection(bounds[1])
                assert bound.overlaps(direct[i][len(column)])
                column.append(bound)
        for radius in ("0", ".001"):
            values = [phase_interval(a, b, radius) for a, b in limits.values()]
            text, signs = render_force(values, arb(floor))
            assert values[0].overlaps(values[1])
            yield dict(vertex=i, red=str(p), radius_rad=radius, panels=list(limits),
                       signs=signs, force_N=text)

    points.update(map(F, ("-.002", "-.0005", "0", ".0005", ".002")))
    points.update(F(i, 4) for i in range(-4, 5))
    spectra = vertices(sorted(points), target, h)
    red = [triangle_red(s, h, g) for s in spectra]
    pairs = quadratures(model, spectra, h, g, *args)
    for radius in ("0", ".001"):
        values = [phase_interval(a, b, radius) for a, b in pairs]
        bounds = [(F(str(v.lower().fmpq())), F(str(v.upper().fmpq()))) for v in values]
        answer = opposite(readings=red, bounds=bounds, floor=floor)
        row = dict(vertices=len(spectra), radius_rad=radius)
        if answer is None:
            yield dict(row, status="unresolved")
            continue
        twins = []
        for key in ("positive", "negative"):
            weights = answer[key]
            s = {}
            for i, w in weights.items():
                for t, a in spectra[i].items():
                    s[t] = s.get(t, 0)+a*w
            assert broaden(s, h, "triangle") == target
            assert triangle_red(s, h, g) == answer["reading"]
            twins.append(s)
        values = [phase_interval(a, b, radius) for a, b in quadratures(model, twins, h, g, *args)]
        text, signs = render_force(values, arb(floor))
        assert signs == [1, -1]
        yield dict(row, status="opposite", red=str(answer["reading"]), force_N=text,
                   spectra=[{str(t): str(p) for t, p in s.items()} for s in twins])


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
