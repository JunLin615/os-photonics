"""Check common unknown transition width. #1110 comment 8235616991."""
from fractions import Fraction as F
from pathlib import Path
import json
import sys
from flint import arb, ctx
from os_photonics.line_kernel_box import challenge
from os_photonics.line_metamer import spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_witness import certify


def study(request, stream):
    previous = {(r["profile"], r["half_width"]): r for r in map(json.loads, stream)
                if r["slope"] == r["radius"] == ".001"}
    basis = prepare(**request["setup"])
    args = dict(basis=basis, spectra=request["alternatives"]["spectra"], floor=arb("1e-28"),
                slope=".001", bias_range=["-.051", "-.049"], mixing_range=[".249", ".251"])
    spectra = [spectrum(**s) for s in args["spectra"]]
    points = sorted(set().union(*spectra))
    limits = dict(normalized_mean=[-1, 1], second=[0, 1], third=[-1, 1])
    units = {t: [certify(basis=basis, limits=limits, mixing=".2503", bias=b,
                         positions=[str(t)], masses=[1])["force_N"] for b in ("0", "-.0502")]
             for t in points}
    for width in ("0", ".001", ".002", ".01"):
        single = challenge(width_range=[width]*2, **args)
        for k, profile in enumerate(single["profiles"]):
            ref = previous[k, width]
            assert profile["signs"] == ref["signs"]
            assert all(arb(x).overlaps(arb(y)) for x, y in zip(profile["force_N"], ref["force_N"]))
    for lo, hi, sample in [("0", ".001", ".0008"), (".001", ".002", ".0015"),
                           (".002", ".01", ".006"), ("0", ".25", ".24")]:
        result = challenge(width_range=[lo, hi], **args)
        for k, profile in enumerate(result["profiles"]):
            total = []
            for s, text in zip(spectra, profile["force_N"]):
                value = arb(0)
                for t, w in s.items():
                    x, y = units[t]
                    r = arb(str(min(1, abs(t)/F(sample))))
                    value += arb(str(w))*((1-r)*x[k]+r*y[k])
                assert arb(text).contains(value)
                total.append(value)
            assert arb(profile["shared_difference_N"]).contains(total[1]-total[0])
        yield result


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text()), sys.stdin):
            print(json.dumps(row, allow_nan=False))
