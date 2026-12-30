"""Global counter phase with finite slopes and transition widths. #1110 comment 8235701948."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval
from os_photonics.line_kernel_box import slope_table, slope_envelope
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force
from os_photonics.line_witness import certify


def study(request, reference):
    setup = request["setup"]
    basis = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    check = prepare(models=setup["models"], band=dict(setup["band"], offset_rad=".11"))
    s1, s2 = [spectrum(**s) for s in request["alternatives"]["spectra"]]
    points = sorted(set(s1) | set(s2))
    diff = {t: s2.get(t, 0)-s1.get(t, 0) for t in points}
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    unit = {t: [certify(basis=check, limits=limits, positions=[str(t)], masses=[1],
                        mixing=".25", bias=b)["force_N"] for b in ("0", "-.05")] for t in points}
    previous = {(r["profile"], r["half_width"]): r for r in map(json.loads, reference)
                if r["slope"] == r["radius"] == ".001"}
    for k, model in enumerate(basis):
        tables = [slope_table(dict(model, coefficients_N=model[key]), points, [".249", ".251"])
                  for key in ("coefficients_N", "quadrature_N")]
        for g in ("0", ".002"):
            def direct(s):
                total = arb(0)
                for t, w in s.items():
                    a, b = unit[t]
                    r = arb(str(min(1, abs(t)/F(g)))) if F(g) else arb(1)
                    total += arb(str(w))*((1-r)*a[k]+r*b[k])
                return total

            spectra = (s1, s2, diff)
            components = [[slope_envelope(table, s, model["remainder_N"], bias_range=["-.051", "-.049"],
                                          slope=".001", half_width=g) for table in tables] for s in spectra]
            for radius in ("0", ".0001", ".001", ".01", ".1"):
                bounds = [phase_interval(a, b, radius) for a, b in components]
                text, signs = render_force(bounds[:2], arb(request["frame"]["floor_N"]))
                if radius == "0":
                    original = previous[k, g]
                    assert signs == original["signs"]
                    assert all(x.overlaps(arb(v)) for x, v in zip(bounds, original["force_N"]))
                if radius == ".01":
                    assert all(x.contains(direct(s)) for x, s in zip(bounds, spectra))
                yield dict(profile=k, width=g, radius_rad=radius, signs=signs,
                           force_N=text, difference_N=bounds[-1].str(more=True))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text()), sys.stdin):
            print(json.dumps(row, allow_nan=False))
