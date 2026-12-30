"""Synthetic four-monitor force intervals, #1110 comment 8238065929."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.optimize import linprog

from os_photonics.line_common_phase import phase_interval
from os_photonics.line_free import triangle_red
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_triangle import quadratures, vertices
from os_photonics.line_uniform import response
from os_photonics.ramp_readings import readings, enclose


def propose(kernel, boxes, sign):
    x = np.r_[np.linspace(-1, 1, 1025), -.001, .001]
    rho = np.clip(x/.001, -1, 1)
    basis = np.column_stack([1+0*x, x, x*x, x**3, (1+rho)/2])
    a, b = [np.polynomial.polynomial.polyval(x, [float(c)*1e24 for c in p]) for p in kernel]
    # Majorize sign*response and minimize the largest box expectation
    # by writing coefficients as differences of nonnegative variables.
    lo, hi = np.asarray(boxes, dtype=float).T
    lp = linprog(np.r_[hi, -lo], np.column_stack([-basis, basis]), -sign*(a+rho*b))
    assert lp.success
    return [F(float(z))*sign/10**24 for z in lp.x[:5]-lp.x[5:]]


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    original = [spectrum(**s) for s in options["spectra"]]
    target = moments(original[0])
    points = set().union(*original)
    h, g = F(".0005"), F(".001")
    floor = arb(request["frame"]["floor_N"])
    args = options["mixing"], options["bias"]
    spectra = vertices(sorted(points), target, h)
    pairs = quadratures(model, spectra, h, g, *args)
    kernels = [response(model[key], *args) for key in ("coefficients_N", "quadrature_N")]
    rng = np.random.default_rng(1594)
    _, m, v, w = target
    for i, (s, pair) in enumerate(zip(spectra, pairs)):
        true = phase_interval(*pair, ".001")
        p = triangle_red(s, h, g)
        for n in (10**6, 10**8, 10**10):
            means = [(n*x+20, n*(1-x)+30) for x in ((1+m)/2, v, (1+w)/2, p)]
            counts = rng.poisson(np.asarray(means, dtype=float)).tolist()
            for ppm in (0, 100, 1000):
                error = F(ppm, 10**6)
                boxes = readings(counts=counts, dark_means=[[20, 30]]*4, relative_error=error,
                                 split_error=error, risk=".01")
                covered = all(lo <= z <= hi for (lo, hi), z in zip(boxes, (*target, p)))
                limits = []
                for kernel in kernels:
                    proposals = [propose(kernel, boxes, sign) for sign in (1, -1)]
                    a, b = [enclose(boxes=boxes, response=kernel, transition=g, ramp=g,
                                    coefficients=c, panels=256, remainder=model["remainder_N"])
                            for c in proposals]
                    limits.append(a.intersection(b))
                estimate = phase_interval(*limits, ".001")
                text, signs = render_force([true, estimate], floor)
                if covered:
                    assert all(a.contains(b) for a, b in zip(limits, pair))
                    assert signs[1] in (0, signs[0])
                yield dict(vertex=i, nominal=n, ppm=ppm, counts=counts, covered=covered,
                           force_N=text, signs=signs)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
