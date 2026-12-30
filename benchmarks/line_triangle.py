"""Synthetic finite-slope witnesses, #1110 comment 8236640467."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx

from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_triangle import average, vertices
from os_photonics.line_uniform import response
from os_photonics.split_exposure import shared


def direct(coeff, t, h, g, q, b, rule):
    # Integrate in noise coordinates U and V using Chebyshev recurrence.
    c = (1-h)*t
    knots = sorted({-1, 0, 1} | {(x-c)/h for x in (-g, 0, g) if abs(x-c) < h})
    total = arb(0)
    for lo, hi in zip(knots, knots[1:]):
        mid = c+h*(lo+hi)/2
        for z, wz in rule:
            u = arb(str((lo+hi)/2))+arb(str((hi-lo)/2))*z
            x = arb(str(c))+arb(str(h))*u
            rho = x/arb(str(g)) if abs(mid) < g else (mid > 0)-(mid < 0)
            for v, wv in rule:
                y = (1-arb(q))*x+arb(q)*v
                f, d = arb(0), arb(0)
                for a in reversed(coeff[1:]):
                    f, d = 2*y*f-d+a, f
                total += ((y*f-d+coeff[0])*(1+3*arb(b)*rho*v)*(1-abs(u))
                          *wz*wv*arb(str(hi-lo))/4)
    return total


def inputs(request):
    frame, pair = request["frame"], request["alternatives"]
    spectra = [spectrum(**s) for s in pair["spectra"]]
    target = moments(spectra[0])
    assert target == moments(spectra[1])
    _, m, v, w = target
    fit = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                 red_pairs=[[x, x] for x in ((1+m)/2, v, (1+w)/2)],
                 alpha=frame["alpha"], nominal_counts=pair["nominal_counts"])
    assert fit["status"] == "compatible"
    return sorted(set().union(*spectra)), target, pair["mixing"], pair["bias"]


def study(request):
    points, target, q, b = inputs(request)
    basis = prepare(**request["setup"])
    rule = [arb.legendre_p_root(12, j, weight=True) for j in range(12)]
    for k, model in enumerate(basis):
        coeff = model["coefficients_N"]
        assert len(coeff) <= 22
        kernel = response(coeff, q, b)
        for h in map(F, ".0001 .0005 .001 .002 .005 .01 .02 .05".split()):
            spectra = vertices(points, target, h)
            for g in map(F, ("0", ".001", ".002")):
                unit = {t: average(kernel, t, h, g) for t in points}
                for t in points:
                    assert unit[t].overlaps(direct(coeff, t, h, g, q, b, rule))
                values = [sum(arb(str(p))*unit[t] for t, p in s.items())+
                          arb(0, model["remainder_N"]) for s in spectra]
                text, signs = render_force(values, arb(request["frame"]["floor_N"]))
                yield dict(profile=k, h=str(h), g=str(g), slope_bound=str(1/h**2),
                           centers=[{str(t): str(p) for t, p in s.items()} for s in spectra],
                           force_N=text, signs=signs)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
