"""Common phase over Lipschitz incident twins, #1110 comment 8236683526."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval
from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_triangle import average, quadratures, vertices
from os_photonics.line_uniform import response


def study(request):
    setup = request["setup"]
    original = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    assert F(setup["band"]["offset_rad"]) == F(".1")
    shifted = prepare(models=setup["models"], band=dict(setup["band"], offset_rad=".11"))
    pair = request["alternatives"]
    first, second = [spectrum(**s) for s in pair["spectra"]]
    target = moments(first)
    assert target == moments(second)
    points = sorted(set(first) | set(second))
    q, bias = pair["mixing"], pair["bias"]
    delta = arb(".01")
    for k, (model, check) in enumerate(zip(original, shifted)):
        kernel = response(check["coefficients_N"], q, bias)
        for h in map(F, ".0001 .0005 .001 .002 .005 .01 .02".split()):
            spectra = vertices(points, target, h)
            assert len(spectra) == 4
            for g in map(F, ("0", ".001", ".002")):
                pairs = quadratures(model, spectra, h, g, q, bias)
                unit = {t: average(kernel, t, h, g) for t in points}
                for s, (a, b) in zip(spectra, pairs):
                    direct = sum(arb(str(p))*unit[t] for t, p in s.items())+arb(0, check["remainder_N"])
                    assert (a*delta.cos()+b*delta.sin()).overlaps(direct)
                for radius in ("0", ".000001", ".00001", ".0001", ".001", ".01"):
                    bounds = [phase_interval(a, b, radius) for a, b in pairs]
                    text, signs = render_force(bounds, arb(request["frame"]["floor_N"]))
                    if 1 in signs and -1 in signs:
                        status = "opposite"
                    elif 0 in signs:
                        status = "unresolved"
                    else:
                        status = "same"
                    yield dict(profile=k, h=str(h), g=str(g), radius_rad=radius, status=status,
                               force_N=text, signs=signs)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
