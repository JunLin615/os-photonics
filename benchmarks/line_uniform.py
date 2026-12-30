"""Continuous incident alternatives. #1110 comment 8236382773."""
from fractions import Fraction as F
from pathlib import Path
import json
from flint import arb, ctx
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_uniform import average, response, support, transferred
from os_photonics.split_exposure import shared


def study(request):
    basis = prepare(**request["setup"])
    pair, frame = request["alternatives"], request["frame"]
    spectra = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set().union(*spectra))
    q, b = pair["mixing"], pair["bias"]
    rule = [arb.legendre_p_root(12, j, weight=True) for j in range(12)]

    def direct(coeff, t, h, g):
        result = arb(0)
        for lo, hi in support(t, h, g):
            for z, wz in rule:
                x = arb(str((lo+hi)/2))+z*arb(str((hi-lo)/2))
                rho = x/arb(str(g)) if abs((lo+hi)/2) < g else (lo+hi > 0)-(lo+hi < 0)
                for v, wv in rule:
                    y = (1-arb(q))*x+arb(q)*v
                    f, d = arb(0), arb(0)
                    for c in reversed(coeff[1:]):
                        f, d = 2*y*f-d+c, f
                    result += wz*wv*(y*f-d+coeff[0])*(1+3*arb(b)*rho*v)*arb(str((hi-lo)/(2*h) if h else 1))/4
        return result

    kernels = [response(m["coefficients_N"], q, b) for m in basis]
    for h in map(F, ("0", ".0001", ".0005", ".001", ".002", ".005", ".01", ".02", ".05")):
        transferred_pair = [transferred(moments(s), h) for s in spectra]
        assert transferred_pair[0] == transferred_pair[1]
        _, m, v, w = transferred_pair[0]
        fit = shared(channels=[frame[k] for k in ("linear", "quadratic", "cubic")],
                     red_pairs=[[x, x] for x in ((1+m)/2, v, (1+w)/2)],
                     alpha=frame["alpha"], nominal_counts=pair["nominal_counts"])
        for g in map(F, ("0", ".001", ".002")):
            for k, model in enumerate(basis):
                exact = {t: average(kernels[k], t, h, g) for t in points}
                check = {t: direct(model["coefficients_N"], t, h, g) for t in points}
                assert all(exact[t].overlaps(check[t]) for t in points)
                diff = {t: spectra[1].get(t, 0)-spectra[0].get(t, 0) for t in points}
                bounds = []
                for s in [*spectra, diff]:
                    value, other = [sum(arb(str(p))*table[t] for t, p in s.items()) for table in (exact, check)]
                    assert value.overlaps(other)
                    bounds.append(value+arb(0, arb(str(sum(map(abs, s.values()))))*model["remainder_N"]))
                text, signs = render_force(bounds[:2], arb(frame["floor_N"]))
                yield dict(profile=k, h=str(h), g=str(g), calibration=fit["status"], signs=signs,
                           force_N=text, difference_N=bounds[2].str(more=True))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
