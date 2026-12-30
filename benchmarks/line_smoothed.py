"""Finite response of the target broadening kernel. #1110 comment 8234449175."""
from fractions import Fraction as F
import json
import sys
from flint import arb, ctx
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def first_crossing(g0, g1, before, after, floor):
    """A segment with no internal support knots, starting in (+,-)."""
    crossings = []
    for s, a, b in zip((1, -1), before, after):
        if not s*a > floor:
            return dict(status="unresolved")
        if s*b > floor:
            continue
        if not s*b < floor:
            return dict(status="unresolved")
        x, y = (arb(str(1/g)) for g in (g0, g1))
        t = (floor-s*a)/(s*b-s*a)
        crossings.append(1/(x+t*(y-x)))
    if not crossings:
        return dict(status="inside")
    first = crossings[0]
    for g in crossings[1:]:
        first = first.min(g)
    return dict(status="crossing", half_width=first)


def study(request):
    pair = request["alternatives"]
    floor = arb(request["frame"]["floor_N"])
    spectra = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set().union(*spectra))
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    basis = prepare(**request["setup"])
    unit = {t: [certify(basis=basis, limits=limits, mixing=pair["mixing"], bias=bias,
                        positions=[str(t)], masses=[1])["force_N"] for bias in ("0", pair["bias"])]
            for t in points}

    def force(g, k, m):
        total = arb(0)
        for t, p in m.items():
            factor = arb(str(min(F(1), abs(t)/g))) if g else arb(1)
            a, b = unit[t]
            total += arb(str(p))*((1-factor)*a[k]+factor*b[k])
        return total

    widths = set(map(F, ("0", ".00001", ".00002", ".00003", ".0001", ".001", ".01", ".25")))
    widths.update(abs(t) for t in points if 0 < abs(t) < F(1, 4))
    rows = []
    edge = dict(status="inside")
    for g in sorted(widths):
        values = [[force(g, k, m) for m in spectra] for k in (0, 1)]
        signs = [[1 if v > floor else -1 if v < -floor else 0 for v in row] for row in values]
        if rows and edge["status"] == "inside":
            previous = rows[-1]
            if previous["width"] == "0":
                if signs[0] != [1, -1]:
                    edge = dict(status="unresolved")
            else:
                edge = first_crossing(F(previous["width"]), g, previous["force_N"][0], values[0], floor)
        rows.append(dict(width=str(g), force_N=values, signs=signs))
    return dict(first_boundary=edge, rows=rows)


if __name__ == "__main__":
    with ctx.workprec(224):
        result = study(json.load(sys.stdin)["request"])
        print(json.dumps(result, default=lambda x: x.str(more=True), allow_nan=False))
