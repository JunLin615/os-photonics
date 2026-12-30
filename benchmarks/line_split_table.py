"""Tailored power monitor design, #1110 comment 8238309569."""
from fractions import Fraction as F
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_split_table import design, half_gap_N, red
from os_photonics.line_uniform import response


def controls(table, kernel):
    a, b = kernel
    for j in range(-8, 9):
        t = F(j, 9) if abs(j) > 1 else F(j, 2000)
        rho = max(-1, min(1, 1000*t))
        x = arb(str(t))
        value = a(x)+arb(str(rho))*b(x)
        p = red(table, t)
        assert 0 <= p <= 1
        pred = F(table["offset_N"])+p*F(table["span_N"])
        assert abs(value-arb(str(pred))) < arb(table["error_N"])


def study(request):
    setup, options = request["setup"], request["alternatives"]
    models = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))
    floor = arb(request["frame"]["floor_N"])
    for i, model in enumerate(models):
        kernels = [response(model[key], options["mixing"], options["bias"])
                   for key in ("coefficients_N", "quadrature_N")]
        for panels in (128, 512, 2048):
            for bits in (16, 20, 24):
                tables = [design(response=k, transition=".001", panels=panels,
                                 bits=bits, remainder_N=model["remainder_N"]) for k in kernels]
                for t, k in zip(tables, kernels):
                    controls(t, k)
                for radius in (".001", ".01"):
                    for error in ("0", "1e-8", "1e-6"):
                        def bound(shift):
                            return half_gap_N(cosine=tables[0], sine=tables[1], radius_rad=radius,
                                              half_error=error, shift=shift)
                        gap = bound(0)
                        limit = None
                        if gap <= floor:
                            lo, hi = 0, 10**12
                            assert bound(1) > floor
                            while hi-lo > 1:
                                mid = (lo+hi)//2
                                if bound(F(mid, 10**12)) <= floor:
                                    lo = mid
                                else:
                                    hi = mid
                            limit = str(F(lo, 10**12))
                        yield dict(profile=i, panels=panels, bits=bits, radius_rad=radius,
                                   half_error=error, gap_N=str(gap), excludes=gap <= floor,
                                   sufficient_shift=limit)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
