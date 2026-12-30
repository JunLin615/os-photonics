"""Bounded spectral slope and continuous center response. #1110 comment 8235429013."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys

from flint import arb, ctx
from os_photonics.line_kernel_box import slope_table, slope_envelope
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_readback import render_force


def study(request, references, clustered):
    frame = request["frame"]
    pair = request["alternatives"]
    floor = arb(frame["floor_N"])
    spectra = [spectrum(**s) for s in pair["spectra"]]
    points = sorted(set().union(*spectra))
    center = F(pair["mixing"])
    if clustered:
        if not references["rows"]:
            raise ValueError("missing smoothed reference rows")
        cases = [("0", "0", row["width"], row) for row in references["rows"]]
        box = [pair["bias"]]*2
    else:
        expected = {(r, s) for r in (".001", ".002") for s in ("0", ".001", ".01", ".1", "1")}
        if len(references) != 10 or {(r["radius"], r["rate"]) for r in references} != expected:
            raise ValueError("expected ten vertex comparisons")
        cases = [(r["radius"], r["rate"], g, r if F(g) <= F(".001") else None)
                 for r in references for g in ("0", ".001", ".002", ".01")]
        box = frame["bias_range"]

    for k, model in enumerate(prepare(**request["setup"])):
        tables = {}
        for radius, rate, width, ref in cases:
            if radius not in tables:
                interval = [center-F(radius), center+F(radius)]
                tables[radius] = slope_table(model, points, interval)
            forces = [slope_envelope(tables[radius], s, model["remainder_N"],
                                     bias_range=box, slope=rate, half_width=width)
                      for s in spectra]
            text, signs = render_force(forces, floor)
            checked = ref is not None and (clustered or k == 0)
            if checked:
                target = ref["force_N"][k] if clustered else ref["force_N"]
                assert signs == (ref["signs"][k] if clustered else ref["signs"])
                assert all(v.overlaps(arb(x)) for v, x in zip(forces, target))
            yield dict(profile=k, radius=radius, slope=rate, half_width=width,
                       force_N=text, signs=signs, checked=checked)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        if len(sys.argv) == 2:
            args = json.loads(Path(sys.argv[1]).read_text())["request"], json.load(sys.stdin), True
        else:
            args = json.loads(path.read_text()), [json.loads(s) for s in sys.stdin], False
        for row in study(*args):
            print(json.dumps(row))
