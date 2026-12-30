"""Exact fourth-monitor agreement for mixed spectra, #1110 comment 8237906875."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval
from os_photonics.line_free import broaden, triangle_red
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_slice import opposite
from os_photonics.line_triangle import quadratures, vertices


def mix(spectra, weights):
    result = {}
    for i, a in weights.items():
        for t, b in spectra[i].items():
            result[t] = result.get(t, 0)+a*b
    return result


def study(request):
    setup = request["setup"]
    pair = request["alternatives"]
    original = [spectrum(**s) for s in pair["spectra"]]
    target = moments(original[0])
    assert target == moments(original[1])
    centers = set().union(*original)
    h, g = F(".0005"), F(".001")
    floor = request["frame"]["floor_N"]
    args = h, g, pair["mixing"], pair["bias"]
    models = []
    for bits in (224, 320):
        with ctx.workprec(bits):
            models.append(prepare(models=setup["models"], band=dict(setup["band"], quadrature=True, bits=bits))[0])
    for extra in (False, True):
        points = centers | (set(map(F, ("-.002", "-.0005", "0", ".0005", ".002"))) if extra else set())
        spectra = vertices(points, target, h)
        pairs = quadratures(models[0], spectra, *args)
        for radius in ("0", ".001"):
            values = [phase_interval(a, b, radius) for a, b in pairs]
            bounds = [(F(str(v.lower().fmpq())), F(str(v.upper().fmpq()))) for v in values]
            for ramp in (".001", ".002", ".01", ".1", "1"):
                row = dict(extra=extra, vertices=len(spectra), radius_rad=radius, ramp=ramp)
                red = [triangle_red(s, h, ramp) for s in spectra]
                result = opposite(readings=red, bounds=bounds, floor=floor)
                if result is None:
                    yield dict(row, status="unresolved")
                    continue
                twins = [mix(spectra, result[k]) for k in ("positive", "negative")]
                for s in twins:
                    assert broaden(s, h, "triangle") == target
                    assert triangle_red(s, h, ramp) == result["reading"]
                checks = []
                for bits, model in zip((224, 320), models):
                    with ctx.workprec(bits):
                        direct = [phase_interval(a, b, radius)
                                  for a, b in quadratures(model, twins, *args)]
                        text, signs = render_force(direct, arb(floor))
                        assert signs == [1, -1]
                        checks.append(text)
                assert all(arb(a).overlaps(arb(b)) for a, b in zip(*checks))
                yield dict(row, status="opposite", red=str(result["reading"]), force_N=checks,
                           spectra=[{str(t): str(p) for t, p in s.items()} for s in twins])


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
