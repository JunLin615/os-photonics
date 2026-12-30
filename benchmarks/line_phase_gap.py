"""Relative phase budgets and power-only ambiguity, #1110 comment 8238191905."""
from decimal import Decimal
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx

from os_photonics.line_free import broaden
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_monitor_span import phase_gap
from os_photonics.line_readback import render_force
from os_photonics.line_triangle import quadratures, vertices
from os_photonics.line_uniform import response


def angle(nrad):
    return str(Decimal(nrad).scaleb(-9))


def bracket(check):
    a, b = 0, 10**6
    assert check(a) and not check(b)
    while b-a > 1:
        mid = (a+b)//2
        if check(mid):
            a = mid
        else:
            b = mid
    return a, b


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    original = [spectrum(**s) for s in options["spectra"]]
    target = moments(original[0])
    h, g = F(".0005"), F(".001")
    args = options["mixing"], options["bias"]
    floor = arb(request["frame"]["floor_N"])
    cosine, sine = [response(model[key], *args) for key in ("coefficients_N", "quadrature_N")]
    for m, k in ((5, 4), (7, 5)):
        for error in ("0", "1e-8"):
            def budget(d):
                return phase_gap(cosine=cosine, sine=sine, remainder_N=model["remainder_N"],
                                 radius_rad=".001", half_error=error, raw_degree=m,
                                 signed_degree=k, separation_rad=angle(2*d))
            a, b = bracket(lambda d: budget(d)["half_gap_N"] <= floor)
            yield dict(raw=m, signed=k, half_error=error, sufficient_nrad=a, unresolved_nrad=b,
                       **{name: str(x) for name, x in budget(a).items()})

    spectra = vertices(sorted(set().union(*original)), target, h)
    pairs = quadratures(model, spectra, h, g, *args)
    for i, (x, _) in enumerate(pairs):
        for j, (y, _) in enumerate(pairs):
            if not x > floor or not y < -floor:
                continue
            w = F(str((-y/(x-y)).mid().fmpq()))
            s = {t: w*spectra[i].get(t, 0)+(1-w)*spectra[j].get(t, 0)
                 for t in set(spectra[i]) | set(spectra[j])}
            assert broaden(s, h, "triangle") == target
            (a, b), = quadratures(model, [s], h, g, *args)
            assert abs(a) < floor and abs(b) > abs(a)

            def endpoints(d):
                r = arb(angle(d))
                force = [a*r.cos()+sign*b*r.sin() for sign in (-1, 1)]
                return render_force(force, floor)

            lo, hi = bracket(lambda d: sorted(endpoints(d)[1]) != [-1, 1])
            # At lo, at least one endpoint is guaranteed inside the floor.
            # The slope has constant sign throughout ±.001.
            u = arb(angle(lo))
            inside = [abs(a*u.cos()+sign*b*u.sin()) < floor for sign in (-1, 1)]
            yield dict(vertices=[i, j], weight=str(w), last_test_nrad=lo,
                       inside_at_last=any(inside), opposite_nrad=hi, force_N=endpoints(hi)[0])


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
